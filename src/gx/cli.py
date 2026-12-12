"""Typer CLI entry point for gx (top-level imports stay stdlib + typer for <50 ms tab completion)."""

from __future__ import annotations

import json
import os
import re
import sys
import uuid
from pathlib import Path
from typing import Optional

import typer
from typer.core import TyperCommand

_HELP_CONTEXT: dict[str, list[str]] = {"help_option_names": ["-h", "--help", "-help"]}
_KRAKEN2_EPILOG = (
    "Examples:\n\n"
    "  gx-kraken2 --ena ERR2984773 --db pluspf --bracken --dry-run\n\n"
    "  gx-kraken2 --db standard-8 --threads 8 --paired R1.fq.gz R2.fq.gz --report out.report --output -\n\n"
    "  gx-kraken2   # launch interactive fuzzy picker in a terminal"
)
_ROOT_EPILOG = (
    "Quickstart:\n\n"
    "  gx doctor                                     Check local RAM, disk & Galaxy auth\n\n"
    "  gx-kraken2 --ena ERR2984773 --db pluspf       Classify ENA reads with 0 MB upload\n\n"
    "  gx viz zymo.report -o taxonomy.html           Build offline interactive HTML dashboard"
)


def _version_callback(value: bool) -> None:
    if value:
        from gx import __version__

        typer.echo(f"gx-cli {__version__}")
        raise typer.Exit()


app = typer.Typer(
    name="gx",
    help="gx-*: Resource-aware local-vs-cloud CLI toolkit for metagenomics.",
    context_settings=_HELP_CONTEXT,
    no_args_is_help=True,
    rich_markup_mode="rich",
    epilog=_ROOT_EPILOG,
)
auth_app = typer.Typer(
    help="Manage Galaxy authentication and server profiles.",
    context_settings=_HELP_CONTEXT,
    no_args_is_help=True,
    rich_markup_mode="rich",
)
cache_app = typer.Typer(
    help="Sync and inspect local CVMFS DB and tool metadata cache.",
    context_settings=_HELP_CONTEXT,
    no_args_is_help=True,
    rich_markup_mode="rich",
)

app.add_typer(auth_app, name="auth", rich_help_panel="Cloud Lifecycle & Auth")
app.add_typer(cache_app, name="cache", rich_help_panel="System & Discovery")


@app.callback()
def _root_options(
    version_flag: bool = typer.Option(
        False,
        "--version",
        "-V",
        callback=_version_callback,
        is_eager=True,
        help="Show gx-cli version and exit.",
    ),
) -> None:
    """Global options for gx."""


def _load_completion_index() -> dict:
    """Read flat completion_index.json in <2 ms without importing heavy libs."""
    cache_env = os.getenv("GX_CACHE_DIR")
    if cache_env:
        idx_path = Path(cache_env).expanduser() / "completion_index.json"
    elif sys.platform == "darwin":
        idx_path = Path.home() / "Library" / "Caches" / "gx" / "completion_index.json"
    elif os.name == "nt":
        base = Path(os.getenv("LOCALAPPDATA") or (Path.home() / "AppData" / "Local"))
        idx_path = base / "gx" / "Cache" / "completion_index.json"
    else:
        base = Path(os.getenv("XDG_CACHE_HOME") or (Path.home() / ".cache"))
        idx_path = base / "gx" / "completion_index.json"

    if not idx_path.exists():
        return {}
    try:
        data = json.loads(idx_path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def _complete_cached_dbs(ctx: typer.Context, incomplete: str) -> list[tuple[str, str]]:
    """<50 ms tab-completion callback for CVMFS database aliases."""
    data = _load_completion_index()
    tool = ctx.params.get("tool") or (ctx.command.name if ctx.command else None) or "kraken2"
    items = data.get("dbs", {}).get(tool, [])
    needle = incomplete.lower()
    force_local = bool(ctx.params.get("force_local"))
    out: list[tuple[str, str]] = []
    for item in items:
        help_txt = item.get("help", "")
        if force_local and "ram unknown" in help_txt.lower():
            continue
        if needle in item["value"].lower() or needle in item.get("raw_id", "").lower():
            out.append((item["value"], help_txt))
        if len(out) >= 40:
            break
    return out


class _SmartKraken2Command(TyperCommand):
    """Context-aware <TAB> completion filtering non-functional options per cloud/local mode."""

    _CLOUD_IRRELEVANT = {"threads", "memory_mapping", "ram", "force_local", "local_db"}
    _CLOUD_INPUT_REDUNDANT = {"r1", "r2", "reads", "paired"}

    def shell_complete(self, ctx: typer.Context, incomplete: str):  # type: ignore[override]
        items = super().shell_complete(ctx, incomplete)
        cloud_forced = bool(ctx.params.get("sra") or ctx.params.get("gx_id") or ctx.params.get("force_cloud"))
        local_hinted = bool(ctx.params.get("local_db") or ctx.params.get("force_local"))
        idx = _load_completion_index()
        has_local = idx.get("local_kraken2")

        blocked: set[str] = set()
        if cloud_forced or (has_local is False and not local_hinted):
            blocked.update(self._CLOUD_IRRELEVANT)
        if ctx.params.get("sra") or ctx.params.get("gx_id"):
            blocked.update(self._CLOUD_INPUT_REDUNDANT)
        if not blocked:
            return items

        blocked_opts: set[str] = set()
        for param in self.get_params(ctx):
            if param.name in blocked:
                blocked_opts.update(param.opts)
                blocked_opts.update(param.secondary_opts)
        return [it for it in items if it.value not in blocked_opts]


def _complete_tools(ctx: typer.Context, incomplete: str) -> list[tuple[str, str]]:
    """<50 ms tab-completion callback for synced microGalaxy tools."""
    data = _load_completion_index()
    needle = incomplete.lower()
    return [
        (item["value"], item.get("help", ""))
        for item in data.get("tools", [])
        if needle in item["value"].lower()
    ][:40]


@app.command(rich_help_panel="System & Discovery")
def version() -> None:
    """Print the installed gx version."""
    from gx import __version__

    typer.echo(f"gx-cli {__version__}")


def _perform_auth_login(
    *,
    server: str,
    api_key: str | None = None,
    password: bool = False,
    email: str | None = None,
    no_browser: bool = False,
    sync: bool | None = None,
    prompt_sync: bool = True,
) -> tuple[str, str]:
    """Shared interactive/non-interactive API key login returning (server_url, api_key)."""
    import getpass
    import webbrowser
    from rich.console import Console

    from gx.auth import (
        AuthError,
        fetch_api_key_via_baseauth,
        load_config,
        normalize_server_url,
        save_api_key,
        save_config,
        verify_credentials,
    )
    from gx.cache import sync_cache
    from gx.paths import get_paths
    from gx.picker import is_interactive_tty

    console = Console()
    paths = get_paths()

    try:
        server_url = normalize_server_url(server)
    except AuthError as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)

    is_tty = is_interactive_tty()

    try:
        if api_key:
            resolved_key = api_key.strip()
        elif password:
            user_email = email or (typer.prompt("Galaxy account email") if is_tty else "")
            if not user_email:
                console.print("[red]Error:[/red] Pass --email in non-interactive mode.")
                raise typer.Exit(code=2)
            user_pw = getpass.getpass("Galaxy password: ") if is_tty else ""
            if not user_pw:
                console.print("[red]Error:[/red] Interactive TTY required for password prompt.")
                raise typer.Exit(code=2)
            resolved_key = fetch_api_key_via_baseauth(server_url, user_email, user_pw)
        else:
            if not is_tty:
                console.print("[red]Error:[/red] Pass --api-key or set GX_API_KEY in non-interactive environments.")
                raise typer.Exit(code=2)
            key_url = f"{server_url}/user/api_key"
            console.print(f"[bold]Galaxy API Key Login[/bold] ({server_url})")
            console.print(f"1. Open [cyan]{key_url}[/cyan] (works with OIDC logins too).")
            console.print("2. Copy or generate your API key and paste it below.")
            if not no_browser:
                webbrowser.open(key_url)
            resolved_key = getpass.getpass("API key (input hidden): ").strip()
            if not resolved_key:
                console.print("[red]Aborted:[/red] Empty API key.")
                raise typer.Exit(code=2)

        with console.status("Verifying API key with Galaxy..."):
            user = verify_credentials(server_url, resolved_key)
        storage_backend = save_api_key(server_url, resolved_key, paths=paths)

        config = load_config(paths)
        config["active_server"] = server_url
        servers = config.setdefault("servers", {})
        servers[server_url] = {
            "email": user.get("email"),
            "username": user.get("username"),
        }
        save_config(config, paths)
    except AuthError as exc:
        console.print(f"[red]Authentication failed:[/red] {exc}")
        raise typer.Exit(code=1)

    quota_nice = user.get("nice_total_disk_usage", "unknown")
    quota_pct = user.get("quota_percent")
    quota_str = f"{quota_nice} ({quota_pct}%)" if quota_pct is not None else str(quota_nice)
    console.print(
        f"[green]Authenticated[/green] as [bold]{user.get('email') or user.get('username')}[/bold] "
        f"on {server_url} | Storage: {storage_backend} | Quota: {quota_str}"
    )
    if "usegalaxy." in server_url:
        console.print("[dim]Data Notice: Public usegalaxy.* storage is unencrypted; use a private --server for IRB/clinical PII data.[/dim]")

    if sync is True or (sync is None and prompt_sync and is_tty and typer.confirm("Sync microGalaxy tools and CVMFS DB cache now?", default=True)):
        with console.status("Syncing Galaxy tool & CVMFS database catalog..."):
            summary = sync_cache(server=server_url, paths=paths)
        console.print(
            f"[green]Cache synced:[/green] {summary['tools_count']} tools, "
            f"{summary['kraken2_dbs_count']} Kraken2 DBs, {summary['histories_count']} histories."
        )
    return server_url, resolved_key


@auth_app.command("login")
def auth_login(
    server: str = typer.Option("usegalaxy.eu", "--server", "-s", help="Galaxy server preset (eu, org, au) or URL."),
    api_key: Optional[str] = typer.Option(None, "--api-key", help="Provide API key non-interactively."),
    password: bool = typer.Option(False, "--password", help="Authenticate via email + password (/api/authenticate/baseauth)."),
    email: Optional[str] = typer.Option(None, "--email", help="Account email for --password authentication."),
    no_browser: bool = typer.Option(False, "--no-browser", help="Do not automatically open the browser API key page."),
    sync: Optional[bool] = typer.Option(None, "--sync/--no-sync", help="Run `gx cache sync` after login."),
) -> None:
    """Authenticate to a Galaxy server and store the API key securely."""
    _perform_auth_login(
        server=server,
        api_key=api_key,
        password=password,
        email=email,
        no_browser=no_browser,
        sync=sync,
        prompt_sync=True,
    )


@auth_app.command("status")
def auth_status(
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    offline: bool = typer.Option(False, "--offline", help="Skip live Galaxy API verification."),
) -> None:
    """Show active server, credential storage source, and live quota."""
    from rich.console import Console

    from gx.auth import AuthError, get_auth_status, verify_credentials

    err_console = Console(stderr=True)
    try:
        status = get_auth_status(server=server)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)

    console = Console()
    console.print(f"Server:       {status.server_url}")
    console.print(f"Credentials:  {status.source}")
    console.print(f"Purge policy: {status.purge_policy}")
    if status.email:
        console.print(f"Saved user:   {status.email}")

    if not status.api_key:
        err_console.print("[yellow]Not logged in.[/yellow] Run: gx auth login")
        raise typer.Exit(code=1)

    if not offline:
        try:
            with err_console.status(f"Verifying credentials on {status.server_url}..."):
                user = verify_credentials(status.server_url, status.api_key)
            quota_nice = user.get("nice_total_disk_usage", "unknown")
            quota_pct = user.get("quota_percent")
            quota_str = f"{quota_nice} ({quota_pct}%)" if quota_pct is not None else str(quota_nice)
            console.print(f"Live user:    [green]{user.get('email') or user.get('username')}[/green]")
            console.print(f"Quota used:   {quota_str}")
        except AuthError as exc:
            err_console.print(f"[red]Live check failed:[/red] {exc}")
            raise typer.Exit(code=1)


@auth_app.command("logout")
def auth_logout(
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
) -> None:
    """Delete stored API key for the active or specified Galaxy server."""
    from rich.console import Console

    from gx.auth import AuthError, delete_api_key, get_auth_status

    console = Console()
    err_console = Console(stderr=True)
    try:
        status = get_auth_status(server=server)
        removed = delete_api_key(status.server_url)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)

    if removed:
        console.print(f"[green]Removed credentials[/green] for {status.server_url}.")
    else:
        console.print(f"No stored credentials found for {status.server_url}.")


@auth_app.command("config")
def auth_config(
    purge_policy: str = typer.Option(..., "--purge-policy", help="Default remote cleanup policy: ask, always, or never."),
) -> None:
    """Update persisted gx preferences (such as remote purge policy)."""
    from rich.console import Console

    from gx.auth import load_config, save_config

    policy = purge_policy.strip().lower()
    if policy not in {"ask", "always", "never"}:
        Console(stderr=True).print("[red]Error:[/red] --purge-policy must be one of: ask, always, never.")
        raise typer.Exit(code=2)
    cfg = load_config()
    cfg["purge_policy"] = policy
    save_config(cfg)
    Console().print(f"[green]Updated purge_policy = '{policy}'.[/green]")


@cache_app.command("sync")
def cache_sync(
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    no_histories: bool = typer.Option(False, "--no-histories", help="Skip syncing user Galaxy histories."),
) -> None:
    """Sync microGalaxy tools and CVMFS database tables to local cache."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console

    from gx.auth import AuthError
    from gx.cache import sync_cache

    console = Console()
    err_console = Console(stderr=True)
    try:
        with err_console.status("Syncing Galaxy tool & CVMFS database catalog..."):
            summary = sync_cache(server=server, with_histories=not no_histories)
    except (AuthError, BioBlendConnectionError, requests.RequestException) as exc:
        err_console.print(f"[red]Cache sync failed:[/red] {exc}")
        raise typer.Exit(code=1)
    console.print(
        f"[green]Synced {summary['server_url']}:[/green] "
        f"{summary['tools_count']} tools, {summary['databases_count']} DB entries "
        f"({summary['kraken2_dbs_count']} Kraken2), {summary['histories_count']} histories."
    )


@cache_app.command("list")
def cache_list(
    tool: str = typer.Option("kraken2", "--tool", "-t", autocompletion=_complete_tools, help="Tool name (e.g. kraken2, bracken, metaphlan, humann)."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    as_json: bool = typer.Option(False, "--json", help="Print JSON output for scripts."),
) -> None:
    """List cached CVMFS databases and estimated RAM requirements."""
    from gx.cache import list_cached_databases

    rows = list_cached_databases(tool_name=tool, server=server)
    if as_json:
        typer.echo(json.dumps(rows, indent=2))
        return

    from rich.console import Console
    from rich.table import Table

    console = Console()
    if not rows:
        console.print(f"[yellow]No cached databases found for '{tool}'.[/yellow] Run: gx cache sync")
        return

    table = Table()
    table.add_column("Alias", style="cyan", no_wrap=True)
    table.add_column("Est. Disk", justify="right")
    table.add_column("Est. RAM", justify="right")
    table.add_column("Safe RAM (1.5x)", justify="right")
    table.add_column("Bracken?", justify="center")
    table.add_column("Label")

    for r in rows:
        disk = f"{r['est_disk_gb']:.1f} GB" if r["est_disk_gb"] is not None else "?"
        est_ram = r["est_ram_gb"]
        ram = f"{est_ram:.1f} GB" if est_ram is not None else "?"
        safe_ram = f"{est_ram * 1.5:.1f} GB" if est_ram is not None else "?"
        bracken = f"yes ({len(r['bracken_matches'])})" if r["bracken_matches"] else "-"
        table.add_row(r["alias"] or r["db_id"][:24], disk, ram, safe_ram, bracken, r["label"][:75])
    console.print(table)


@app.command(rich_help_panel="System & Discovery")
def doctor(
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    offline: bool = typer.Option(False, "--offline", help="Skip live Galaxy API check."),
) -> None:
    """Inspect local RAM, cgroups, disk, WSL2/I/O, Galaxy auth, and cache health."""
    from rich.console import Console
    from rich.table import Table

    from gx.auth import AuthError, get_auth_status, verify_credentials
    from gx.cache import list_cached_databases, list_cached_tools
    from gx.paths import get_paths
    from gx.probe import probe_system

    console = Console()
    paths = get_paths()
    probe = probe_system(paths=paths)

    table = Table()
    table.add_column("Check", style="bold")
    table.add_column("Status / Value")

    py_ok = sys.version_info >= (3, 11)
    table.add_row("Python", f"{sys.version.split()[0]} ({'OK' if py_ok else 'Requires >=3.11'})")
    cg = f" | cgroup limit: {probe.cgroup_limit_gb:.1f} GB" if probe.cgroup_limit_gb is not None else ""
    table.add_row("Memory", f"Total {probe.total_ram_gb:.1f} GB | Avail {probe.available_ram_gb:.1f} GB | Usable {probe.usable_ram_gb:.1f} GB{cg}")
    table.add_row("CPU / Disk", f"{probe.cpu_cores} cores | Staging free: {probe.staging_free_gb:.1f} GB | CWD free: {probe.output_free_gb:.1f} GB")
    table.add_row("Local kraken2", probe.local_kraken2 or "Not installed")
    if probe.is_wsl2:
        wsl_note = "WSL2 detected" + (" [yellow]- slow /mnt/ Windows I/O path[/yellow]" if probe.slow_mnt_warning else "")
        table.add_row("Environment", wsl_note)

    try:
        st = get_auth_status(server=server, paths=paths)
        if not st.api_key:
            table.add_row("Galaxy Auth", f"[yellow]Missing[/yellow] on {st.server_url} (run `gx auth login`)")
        elif offline:
            table.add_row("Galaxy Auth", f"Key present ({st.source}, {st.server_url}, offline)")
        else:
            with Console(stderr=True).status(f"Checking Galaxy credentials on {st.server_url}..."):
                user = verify_credentials(st.server_url, st.api_key)
            q_pct = user.get("quota_percent")
            q_nice = user.get("nice_total_disk_usage", "?")
            q_pct_str = f" ({q_pct}%)" if q_pct is not None else ""
            table.add_row("Galaxy Auth", f"[green]OK[/green] {user.get('email') or user.get('username')} ({st.source}) | Quota: {q_nice}{q_pct_str}")
    except AuthError as exc:
        table.add_row("Galaxy Auth", f"[red]Error:[/red] {exc}")

    tools_n = len(list_cached_tools(server=server, paths=paths))
    dbs_n = len(list_cached_databases("kraken2", server=server, paths=paths))
    table.add_row("Metadata Cache", f"{tools_n} tools | {dbs_n} Kraken2 DBs" + (" (run `gx cache sync`)" if dbs_n == 0 else ""))
    console.print(table)


@app.command(rich_help_panel="System & Discovery")
def pick(
    target: str = typer.Argument("db", help="What to pick: db, fastq, or tool."),
    tool: str = typer.Option("kraken2", "--tool", "-t", help="Tool for DB picking."),
) -> None:
    """Open the interactive fuzzy picker for CVMFS DBs, local FASTQs, or tools."""
    from rich.console import Console

    from gx.cache import list_cached_databases, list_cached_tools
    from gx.dispatch import estimate_kraken2_ram_gb
    from gx.picker import PickItem, discover_fastq_pairs, is_interactive_tty, peek_fastq_preview, pick_item
    from gx.probe import probe_system

    console = Console()
    if not is_interactive_tty():
        console.print("[red]Error:[/red] `gx pick` requires an interactive terminal (TTY).")
        raise typer.Exit(code=2)

    items: list[PickItem] = []
    if target == "db":
        from gx.cache import ensure_cache_fresh

        ensure_cache_fresh()
        probe = probe_system()
        rows = list_cached_databases(tool_name=tool)
        if not rows:
            console.print("[yellow]Cache empty.[/yellow] Run: gx cache sync")
            raise typer.Exit(code=1)
        for r in rows:
            req = estimate_kraken2_ram_gb(r["est_disk_gb"], r["est_ram_gb"])
            safe = round(req * 1.5, 1)
            verdict = "LOCAL POSSIBLE (if binary+DB)" if probe.usable_ram_gb >= safe else "CLOUD (usegalaxy.eu)"
            alias = r["alias"] or r["db_id"][:24]
            bracken_s = f"{len(r['bracken_matches'])} match(es)" if r["bracken_matches"] else "None"
            preview = (
                f"Alias: {alias}\n"
                f"CVMFS Key: {r['db_id']}\n"
                f"Est. Disk: {r['est_disk_gb'] or '?'} GB | Safe RAM: {safe} GB\n"
                f"Your Usable RAM: {probe.usable_ram_gb:.1f} GB -> {verdict}\n"
                f"Bracken Matches: {bracken_s}\n\n{r['label']}"
            )
            items.append(PickItem(value=alias, label=f"{alias:<20} | SafeRAM ~{safe:>5.1f}GB | {verdict}", preview=preview, search_text=r["label"]))
    elif target == "fastq":
        for cand in discover_fastq_pairs():
            prev_r1 = peek_fastq_preview(cand.r1)
            prev_r2 = f"\nR2: {cand.r2.name}\n{peek_fastq_preview(cand.r2)}" if cand.r2 else ""
            preview = f"Sample: {cand.sample}\nR1: {cand.r1.name}\n{prev_r1}{prev_r2}"
            items.append(PickItem(value=cand.sample, label=cand.label, preview=preview))
    elif target == "tool":
        for t in list_cached_tools():
            items.append(PickItem(value=t["name"], label=f"{t['name']:<15} | {t['version']}", preview=f"Tool: {t['name']}\nID: {t['tool_id']}"))
    else:
        console.print(f"[red]Unknown target:[/red] {target}. Choose db, fastq, or tool.")
        raise typer.Exit(code=2)

    if not items:
        console.print(f"[yellow]No {target} items found.[/yellow]")
        raise typer.Exit(code=1)

    chosen = pick_item(items, title=f"gx pick {target}")
    if not chosen:
        raise typer.Exit(code=130)
    typer.echo(chosen.value)


def _pick_db_interactively(usable_ram_gb: float, *, server: str | None = None) -> dict:
    from gx.cache import ensure_cache_fresh, list_cached_databases
    from gx.dispatch import estimate_kraken2_ram_gb
    from gx.picker import PickItem, pick_item

    ensure_cache_fresh(server=server)
    rows = list_cached_databases("kraken2", server=server)
    items: list[PickItem] = []
    by_key: dict[str, dict] = {}
    for r in rows:
        req = estimate_kraken2_ram_gb(r["est_disk_gb"], r["est_ram_gb"])
        safe = round(req * 1.5, 1)
        verdict = "CLOUD" if usable_ram_gb < safe else "LOCAL/CLOUD"
        alias = r["alias"] or r["db_id"]
        by_key[alias] = r
        preview = (
            f"Alias: {alias}\nCVMFS Key: {r['db_id']}\n"
            f"Safe RAM: {safe} GB (Laptop usable: {usable_ram_gb:.1f} GB -> {verdict})\n"
            f"Bracken matches: {len(r['bracken_matches'])}\n\n{r['label']}"
        )
        items.append(PickItem(value=alias, label=f"{alias:<20} | ~{safe:>5.1f}GB RAM | {verdict}", preview=preview, search_text=r["label"]))
    chosen = pick_item(items, title="Select Kraken2 Database")
    if not chosen:
        raise typer.Exit(code=130)
    return by_key[chosen.value]


