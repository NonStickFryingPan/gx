"""Authentication, Galaxy server profiles, credential storage, and resilient BioBlend client."""

from __future__ import annotations

import json
import os
import stat
import time
import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, TypeVar
from urllib.parse import urlparse

from gx import __version__
from gx.paths import GxPaths, get_paths

T = TypeVar("T")

KEYRING_SERVICE = "gx-cli"
DEFAULT_SERVER_URL = "https://usegalaxy.eu"

SERVER_PRESETS: dict[str, str] = {
    "eu": "https://usegalaxy.eu",
    "usegalaxy.eu": "https://usegalaxy.eu",
    "org": "https://usegalaxy.org",
    "usegalaxy.org": "https://usegalaxy.org",
    "au": "https://usegalaxy.org.au",
    "usegalaxy.org.au": "https://usegalaxy.org.au",
}

FAILOVER_SERVERS: tuple[str, ...] = (
    "https://usegalaxy.eu",
    "https://usegalaxy.org",
    "https://usegalaxy.org.au",
)


class AuthError(RuntimeError):
    """Raised on authentication, config, or credential failure."""


@dataclass(frozen=True)
class AuthStatus:
    """Resolved authentication and server profile state."""

    server_url: str
    api_key: str | None
    source: str
    purge_policy: str
    email: str | None = None
    username: str | None = None


def normalize_server_url(server: str) -> str:
    """Resolve preset aliases and validate an http(s) Galaxy base URL."""
    raw = server.strip()
    if not raw:
        return DEFAULT_SERVER_URL
    preset = SERVER_PRESETS.get(raw.lower())
    if preset:
        return preset
    if "://" not in raw:
        raw = f"https://{raw}"
    parsed = urlparse(raw)
    if parsed.scheme not in {"http", "https"} or not parsed.netloc:
        raise AuthError(f"Invalid Galaxy server URL: {server!r}")
    path = parsed.path.rstrip("/")
    return f"{parsed.scheme}://{parsed.netloc}{path}"


def load_config(paths: GxPaths | None = None) -> dict[str, Any]:
    """Read config.toml or return defaults."""
    paths = paths or get_paths()
    if not paths.config_file.exists():
        return {"active_server": DEFAULT_SERVER_URL, "purge_policy": "ask", "servers": {}}
    try:
        data = tomllib.loads(paths.config_file.read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise AuthError(f"Failed to read {paths.config_file}: {exc}") from exc
    data.setdefault("active_server", DEFAULT_SERVER_URL)
    data.setdefault("purge_policy", "ask")
    data.setdefault("servers", {})
    return data


def save_config(config: dict[str, Any], paths: GxPaths | None = None) -> None:
    """Write config.toml atomically using valid TOML string literals."""
    paths = paths or get_paths()
    paths.ensure_dirs()
    lines = [
        f"active_server = {json.dumps(str(config.get('active_server', DEFAULT_SERVER_URL)))}",
        f"purge_policy = {json.dumps(str(config.get('purge_policy', 'ask')))}",
    ]
    servers = config.get("servers", {})
    for url, meta in sorted(servers.items()):
        if not isinstance(meta, dict):
            continue
        lines.append("")
        lines.append(f"[servers.{json.dumps(url)}]")
        for k, v in sorted(meta.items()):
            if v is not None:
                lines.append(f"{k} = {json.dumps(v)}")
    content = "\n".join(lines) + "\n"
    tmp = paths.config_dir / f".config.toml.{os.getpid()}.tmp"
    tmp.write_text(content, encoding="utf-8")
    os.replace(tmp, paths.config_file)


def _read_fallback_file(cred_path: Path) -> dict[str, str]:
    if not cred_path.exists():
        return {}
    if os.name == "posix":
        mode = stat.S_IMODE(cred_path.stat().st_mode)
        if mode & 0o077:
            raise AuthError(
                f"Unsafe permissions ({oct(mode)}) on {cred_path}. Run: chmod 600 {cred_path}"
            )
    try:
        data = json.loads(cred_path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError) as exc:
        raise AuthError(f"Failed to read {cred_path}: {exc}") from exc


def _write_fallback_file(cred_path: Path, data: dict[str, str]) -> None:
    cred_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = cred_path.parent / f".credentials.{os.getpid()}.tmp"
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(data, indent=2) + "\n")
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    os.replace(tmp, cred_path)
    if os.name == "posix":
        os.chmod(cred_path, 0o600)


def save_api_key(server_url: str, api_key: str, paths: GxPaths | None = None) -> str:
    """Persist API key in OS keyring, falling back to an atomic 0o600 file."""
    paths = paths or get_paths()
    paths.ensure_dirs()
    server_url = normalize_server_url(server_url)

    import keyring
    from keyring.errors import KeyringError

    try:
        keyring.set_password(KEYRING_SERVICE, server_url, api_key)
        # Remove any stale plaintext entry if keyring succeeded.
        if paths.credentials_file.exists():
            stored = _read_fallback_file(paths.credentials_file)
            if server_url in stored:
                stored.pop(server_url, None)
                _write_fallback_file(paths.credentials_file, stored)
        return "keyring"
    except (KeyringError, RuntimeError):
        stored = _read_fallback_file(paths.credentials_file) if paths.credentials_file.exists() else {}
        stored[server_url] = api_key
        _write_fallback_file(paths.credentials_file, stored)
        return "file (0600)"


def load_api_key(
    server_url: str,
    *,
    api_key_override: str | None = None,
    paths: GxPaths | None = None,
) -> tuple[str | None, str]:
    """Resolve API key from flag -> GX_API_KEY env -> OS keyring -> 0o600 fallback file."""
    if api_key_override:
        return api_key_override.strip(), "flag"
    env_key = os.getenv("GX_API_KEY")
    if env_key:
        return env_key.strip(), "env"

    paths = paths or get_paths()
    server_url = normalize_server_url(server_url)

    import keyring
    from keyring.errors import KeyringError

    try:
        key = keyring.get_password(KEYRING_SERVICE, server_url)
        if key:
            return key.strip(), "keyring"
    except (KeyringError, RuntimeError):
        pass

    stored = _read_fallback_file(paths.credentials_file)
    key = stored.get(server_url)
    if key:
        return key.strip(), "file (0600)"
    return None, "missing"


def delete_api_key(server_url: str, paths: GxPaths | None = None) -> bool:
    """Remove stored credentials for a server from keyring and fallback file."""
    paths = paths or get_paths()
    server_url = normalize_server_url(server_url)
    removed = False

    import keyring
    from keyring.errors import KeyringError

    try:
        keyring.delete_password(KEYRING_SERVICE, server_url)
        removed = True
    except (KeyringError, RuntimeError):
        pass

    if paths.credentials_file.exists():
        stored = _read_fallback_file(paths.credentials_file)
        if server_url in stored:
            stored.pop(server_url, None)
            _write_fallback_file(paths.credentials_file, stored)
            removed = True
    return removed


def retry_galaxy_call(fn: Callable[[], T], *, retries: int = 3, base_delay: float = 1.0) -> T:
    """Retry transient HTTP 502/503/504 and network errors (BioBlend already retries 429)."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError

    last_exc: Exception | None = None
    for attempt in range(retries + 1):
        try:
            return fn()
        except BioBlendConnectionError as exc:
            if getattr(exc, "status_code", None) not in {502, 503, 504} or attempt >= retries:
                raise
            last_exc = exc
        except (
            requests.exceptions.ConnectionError,
            requests.exceptions.Timeout,
            requests.exceptions.ChunkedEncodingError,
        ) as exc:
            if attempt >= retries:
                raise
            last_exc = exc
        time.sleep(base_delay * (2**attempt))
    assert last_exc is not None
    raise last_exc


def make_client(server_url: str, api_key: str) -> Any:
    """Create a BioBlend GalaxyInstance configured with gx user-agent."""
    from bioblend.galaxy import GalaxyInstance

    return GalaxyInstance(
        url=normalize_server_url(server_url),
        key=api_key,
        user_agent=f"gx-cli/{__version__}",
    )


def fetch_api_key_via_baseauth(server_url: str, email: str, password: str) -> str:
    """Fetch a Galaxy API key via /api/authenticate/baseauth for non-OIDC accounts."""
    import requests

    url = f"{normalize_server_url(server_url)}/api/authenticate/baseauth"
    try:
        resp = requests.get(url, auth=(email, password), timeout=15)
    except requests.RequestException as exc:
        raise AuthError(f"Failed to contact {url}: {exc}") from exc

    if resp.status_code in {401, 403}:
        raise AuthError(
            "Password login rejected. If you sign in with OIDC (LifeScience, NFDI, Helmholtz, EGI), "
            f"copy your API key from {normalize_server_url(server_url)}/user/api_key instead."
        )
    if resp.status_code != 200:
        raise AuthError(f"Galaxy authentication failed (HTTP {resp.status_code}): {resp.text[:200]}")

    try:
        payload = resp.json()
    except ValueError as exc:
        raise AuthError(f"Galaxy /api/authenticate/baseauth returned invalid JSON: {exc}") from exc
    key = payload.get("api_key")
    if not key:
        raise AuthError("Galaxy /api/authenticate/baseauth did not return an api_key.")
    return str(key)


def verify_credentials(server_url: str, api_key: str) -> dict[str, Any]:
    """Validate API key live against Galaxy /api/users/current and return user profile."""
    from bioblend import ConnectionError as BioBlendConnectionError

    url = normalize_server_url(server_url)
    try:
        with make_client(url, api_key) as gi:
            user = retry_galaxy_call(gi.users.get_current_user)
    except BioBlendConnectionError as exc:
        if getattr(exc, "status_code", None) in {401, 403}:
            raise AuthError(f"Invalid or expired Galaxy API key for {url}.") from exc
        raise AuthError(f"Galaxy API error ({url}): {exc}") from exc
    if not isinstance(user, dict) or not user.get("id"):
        raise AuthError(f"API key did not resolve to an authenticated user on {url}.")
    return user


def get_auth_status(
    *,
    server: str | None = None,
    api_key_override: str | None = None,
    paths: GxPaths | None = None,
) -> AuthStatus:
    """Resolve active server, credentials, and saved user metadata."""
    paths = paths or get_paths()
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    key, source = load_api_key(server_url, api_key_override=api_key_override, paths=paths)
    server_meta = config.get("servers", {}).get(server_url, {})
    return AuthStatus(
        server_url=server_url,
        api_key=key,
        source=source,
        purge_policy=str(config.get("purge_policy", "ask")),
        email=server_meta.get("email"),
        username=server_meta.get("username"),
    )


def probe_server_health(server_url: str, *, timeout: float = 5.0) -> tuple[bool, str | None]:
    """Check GET /api/version with strict JSON validation (usegalaxy.org returns 200 HTML on non-/api/ paths)."""
    import requests

    url = f"{normalize_server_url(server_url)}/api/version"
    try:
        resp = requests.get(url, timeout=timeout)
    except requests.RequestException as exc:
        return False, str(exc)
    if resp.status_code != 200:
        return False, f"HTTP {resp.status_code}"
    try:
        payload = resp.json()
    except ValueError:
        return False, "Non-JSON response"
    if not isinstance(payload, dict) or not payload.get("version_major"):
        return False, "Missing version_major in /api/version"
    return True, str(payload["version_major"])


def select_healthy_server(
    primary_url: str,
    *,
    fallback_urls: tuple[str, ...] = FAILOVER_SERVERS,
    tool_name: str | None = None,
    db_arg: str | None = None,
    require_auth: bool = False,
    require_bracken: bool = False,
    paths: GxPaths | None = None,
    health_fn: Callable[[str], tuple[bool, str | None]] = probe_server_health,
) -> tuple[str, str | None]:
    """Pick primary server if healthy, or fail over to a healthy backup server with DB/auth parity."""
    from gx.cache import resolve_db_identifier

    paths = paths or get_paths()
    primary = normalize_server_url(primary_url)
    primary_ok, primary_info = health_fn(primary)
    if primary_ok:
        return primary, None

    candidates = [normalize_server_url(u) for u in fallback_urls if normalize_server_url(u) != primary]
    skipped: list[str] = []
    for cand in candidates:
        ok, info = health_fn(cand)
        if not ok:
            skipped.append(f"{cand} ({info})")
            continue
        if require_auth:
            key, _ = load_api_key(cand, paths=paths)
            if not key:
                skipped.append(f"{cand} (no credentials)")
                continue
        if tool_name and db_arg:
            entry = resolve_db_identifier(db_arg, tool_name, server=cand, paths=paths)
            if entry is None:
                skipped.append(f"{cand} (missing DB {db_arg!r})")
                continue
            if require_bracken and not entry.get("bracken_matches"):
                skipped.append(f"{cand} (no Bracken match for {db_arg!r})")
                continue
        return cand, f"Primary {primary} unavailable ({primary_info}); failing over to {cand}."

    detail = f" Backups checked: {', '.join(skipped)}." if skipped else ""
    return primary, f"Primary {primary} unavailable ({primary_info}); no suitable backup found.{detail}"
