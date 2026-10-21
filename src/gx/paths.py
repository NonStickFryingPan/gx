"""XDG directory and file path resolution for gx (never uses /tmp)."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from platformdirs import user_cache_path, user_config_path, user_data_path

APP_NAME = "gx"


@dataclass(frozen=True)
class GxPaths:
    """Resolved config, cache, and persistent data directories."""

    config_dir: Path
    cache_dir: Path
    data_dir: Path

    @property
    def config_file(self) -> Path:
        return self.config_dir / "config.toml"

    @property
    def credentials_file(self) -> Path:
        return self.config_dir / "credentials.json"

    @property
    def catalog_db(self) -> Path:
        return self.cache_dir / "catalog.sqlite"

    @property
    def completion_index(self) -> Path:
        return self.cache_dir / "completion_index.json"

    @property
    def staging_dir(self) -> Path:
        return self.cache_dir / "staging"

    @property
    def tus_dir(self) -> Path:
        return self.data_dir / "tus_storage"

    @property
    def state_db(self) -> Path:
        return self.data_dir / "state.db"

    def ensure_dirs(self) -> None:
        """Create required directories, keeping config/data private when possible."""
        for directory, mode in (
            (self.config_dir, 0o700),
            (self.cache_dir, 0o755),
            (self.staging_dir, 0o755),
            (self.data_dir, 0o700),
            (self.tus_dir, 0o700),
        ):
            directory.mkdir(parents=True, exist_ok=True)
            if os.name == "posix":
                try:
                    os.chmod(directory, mode)
                except OSError:
                    pass


def get_paths() -> GxPaths:
    """Resolve XDG paths with GX_* environment variable overrides for isolation."""
    cfg = os.getenv("GX_CONFIG_DIR")
    cache = os.getenv("GX_CACHE_DIR")
    data = os.getenv("GX_DATA_DIR")
    return GxPaths(
        config_dir=Path(cfg).expanduser() if cfg else user_config_path(APP_NAME),
        cache_dir=Path(cache).expanduser() if cache else user_cache_path(APP_NAME),
        data_dir=Path(data).expanduser() if data else user_data_path(APP_NAME),
    )
