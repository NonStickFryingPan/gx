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
_METAPHLAN_EPILOG = (
    "Examples:\n\n"
    "  gx-metaphlan --ena ERR2984773 --db mpa-vjun23 --dry-run\n\n"
    "  gx-metaphlan --paired R1.fq.gz R2.fq.gz --db mpa-vjun23 -o profile.tsv\n\n"
    "  gx-metaphlan --r1 R1.fq.gz --db mpa-vjan25 --nproc 8 -o -  # drops --nproc on Galaxy"
)
_ROOT_EPILOG = (
    "Quickstart:\n\n"
    "  gx doctor                                     Check local RAM, disk & Galaxy auth\n\n"
    "  gx-kraken2 --ena ERR2984773 --db pluspf       Classify ENA reads with 0 MB upload\n\n"
    "  gx-metaphlan --ena ERR2984773 --db mpa-vjun23 Profile species with MetaPhlAn 4\n\n"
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


class _SmartCommand(TyperCommand):
    """Context-aware <TAB> completion filtering non-functional options per tool and mode."""

    _CLOUD_IRRELEVANT = {"threads", "nproc", "memory_mapping", "ram", "force_local", "local_db"}
    _CLOUD_INPUT_REDUNDANT = {"r1", "r2", "reads", "paired", "input_files"}

    def shell_complete(self, ctx: typer.Context, incomplete: str):  # type: ignore[override]
        items = super().shell_complete(ctx, incomplete)
        cloud_forced = bool(ctx.params.get("sra") or ctx.params.get("gx_id") or ctx.params.get("force_cloud"))
        local_hinted = bool(ctx.params.get("local_db") or ctx.params.get("force_local"))
        idx = _load_completion_index()
        cmd_name = (ctx.command.name if ctx.command else None) or "kraken2"
        has_local = idx.get(f"local_{cmd_name}")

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


_SmartKraken2Command = _SmartCommand


def _maybe_confirm_non_sensitive(
    server_url: str,
    input_mode: str,
    confirm_flag: bool,
    is_tty: bool,
    err_console: object,
) -> None:
    """Warn or prompt before uploading local reads to unencrypted public usegalaxy.* servers."""
    if input_mode != "local" or "usegalaxy." not in server_url or confirm_flag:
        return
    if is_tty:
        if not typer.confirm(
            f"Public {server_url} storage is unencrypted. Confirm these reads contain NO protected human PII?",
            default=True,
            err=True,
        ):
            raise typer.Exit(code=130)
    else:
        err_console.print(  # type: ignore[attr-defined]
            f"[dim]Data Notice: Public {server_url} storage is unencrypted; "
            "pass --confirm-non-sensitive to acknowledge non-PII reads.[/dim]"
        )


def _resolve_cloud_server_with_failover(
    *,
    primary_url: str,
    explicit_server: str | None,
    auto_failover: bool,
    tool_name: str,
    db_arg: str,
    require_bracken: bool,
    paths: object,
    err_console: object,
) -> tuple[str, dict | None]:
    """Return (active_server_url, backup_db_entry_or_None) with CVMFS DB parity checks on failover."""
    from gx.auth import select_healthy_server
    from gx.cache import resolve_db_identifier

    if not auto_failover or explicit_server is not None:
        return primary_url, None
    chosen, note = select_healthy_server(
        primary_url,
        tool_name=tool_name,
        db_arg=db_arg,
        require_auth=True,
        require_bracken=require_bracken,
        paths=paths,  # type: ignore[arg-type]
    )
    if note:
        err_console.print(f"[yellow]Failover Notice:[/yellow] {note}")  # type: ignore[attr-defined]
    if chosen != primary_url:
        backup_entry = resolve_db_identifier(db_arg, tool_name, server=chosen, paths=paths)  # type: ignore[arg-type]
        return chosen, backup_entry
    return primary_url, None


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


@app.command(cls=_SmartCommand, rich_help_panel="Metagenomics Analysis", epilog=_KRAKEN2_EPILOG)
def kraken2(
    ctx: typer.Context,
    input_files: Optional[list[Path]] = typer.Argument(None, help="Native positional FASTQ/FASTA files (1 single-end, 2 paired)."),
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", rich_help_panel="Input Sources", help="Forward FASTQ/FASTA(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", rich_help_panel="Input Sources", help="Reverse FASTQ/FASTA(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", rich_help_panel="Input Sources", help="Single-end FASTQ/FASTA(.gz/.bz2) reads."),
    paired: bool = typer.Option(False, "--paired", rich_help_panel="Input Sources", help="Native Kraken2 paired flag (with 2 positional files)."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", rich_help_panel="Input Sources", help="Cloud-resident ENA/SRA accession (e.g. ERR2984773)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", rich_help_panel="Input Sources", help="Existing Galaxy dataset (HDA) or paired collection ID."),
    db: Optional[str] = typer.Option(None, "--db", autocompletion=_complete_cached_dbs, rich_help_panel="Database & Outputs", help="Kraken2 DB alias (e.g. pluspf), CVMFS ID, or local DB dir."),
    report: Optional[Path] = typer.Option(None, "--report", rich_help_panel="Database & Outputs", help="Native Kraken2 report output path."),
    output: Optional[str] = typer.Option(None, "--output", "-o", rich_help_panel="Database & Outputs", help="Report path (or per-read classifications / '-' for pipe-safe stdout)."),
    classified_out: Optional[str] = typer.Option(None, "--classified-out", rich_help_panel="Database & Outputs", help="Write classified reads via Galaxy split_reads (supports '#' for paired _1/_2)."),
    unclassified_out: Optional[str] = typer.Option(None, "--unclassified-out", rich_help_panel="Database & Outputs", help="Write unclassified reads via Galaxy split_reads (supports '#' for paired _1/_2)."),
    bracken: bool = typer.Option(False, "--bracken", rich_help_panel="Database & Outputs", help="Chain Bracken species abundance in the cloud when DB matches."),
    allow_skip_bracken: bool = typer.Option(False, "--allow-skip-bracken", rich_help_panel="Database & Outputs", help="Run Kraken2-only if no compatible Bracken DB matches."),
    save_classifications: bool = typer.Option(False, "--save-read-classifications", rich_help_panel="Database & Outputs", help="Also download multi-GB per-read classifications."),
    force_overwrite: bool = typer.Option(False, "--force", rich_help_panel="Database & Outputs", help="Overwrite existing local output files."),
    threads: int = typer.Option(4, "--threads", "-t", rich_help_panel="Kraken2 Parameters", help="Threads (local runs only; auto-managed on Galaxy)."),
    use_names: bool = typer.Option(True, "--use-names/--no-use-names", rich_help_panel="Kraken2 Parameters", help="Print scientific names instead of just taxids."),
    gzip_compressed: bool = typer.Option(False, "--gzip-compressed", hidden=True, help="Input reads are gzip-compressed (auto-detected)."),
    bzip2_compressed: bool = typer.Option(False, "--bzip2-compressed", hidden=True, help="Input reads are bzip2-compressed (auto-detected)."),
    memory_mapping: bool = typer.Option(False, "--memory-mapping", hidden=True, help="Avoid loading database into RAM locally (ignored on Galaxy)."),
    ram: Optional[str] = typer.Option(None, "--ram", "--memory", hidden=True, help="Client RAM hint (ignored on Galaxy)."),
    confidence: float = typer.Option(0.0, "--confidence", rich_help_panel="Kraken2 Parameters", help="Kraken2 confidence score threshold (0.0-1.0)."),
    min_base_quality: int = typer.Option(0, "--minimum-base-quality", rich_help_panel="Kraken2 Parameters", help="Minimum base quality score."),
    legacy_min_bq: Optional[int] = typer.Option(None, "--min-base-quality", hidden=True, help="Alias for --minimum-base-quality."),
    minimum_hit_groups: int = typer.Option(2, "--minimum-hit-groups", rich_help_panel="Kraken2 Parameters", help="Minimum hit groups."),
    quick: bool = typer.Option(False, "--quick", rich_help_panel="Kraken2 Parameters", help="Enable Kraken2 quick mode."),
    use_mpa_style: bool = typer.Option(False, "--use-mpa-style", rich_help_panel="Kraken2 Parameters", help="Format report using MetaPhlAn (MPA) style."),
    report_zero_counts: bool = typer.Option(False, "--report-zero-counts", rich_help_panel="Kraken2 Parameters", help="Include taxa with 0 assigned reads in report."),
    report_minimizer_data: bool = typer.Option(False, "--report-minimizer-data", rich_help_panel="Kraken2 Parameters", help="Include minimizer and distinct minimizer columns in report."),
    dry_run: bool = typer.Option(False, "--dry-run", rich_help_panel="Dispatch & Cloud Control", help="Show local resource probe & dispatch decision without executing."),
    force_cloud: bool = typer.Option(False, "--force-cloud", rich_help_panel="Dispatch & Cloud Control", help="Force execution on Galaxy cloud."),
    force_local: bool = typer.Option(False, "--force-local", rich_help_panel="Dispatch & Cloud Control", help="Force local execution (requires local kraken2 + --local-db)."),
    local_db: Optional[Path] = typer.Option(None, "--local-db", rich_help_panel="Dispatch & Cloud Control", help="Local Kraken2 DB directory for --force-local / local execution."),
    server: Optional[str] = typer.Option(None, "--server", "-s", rich_help_panel="Dispatch & Cloud Control", help="Galaxy server preset or URL (pins server and disables failover)."),
    auto_failover: bool = typer.Option(True, "--auto-failover/--no-auto-failover", rich_help_panel="Dispatch & Cloud Control", help="Fail over to healthy backup usegalaxy.* servers with DB parity."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", rich_help_panel="Dispatch & Cloud Control", help="Confirm local reads contain no protected human PII before public upload."),
    purge: Optional[bool] = typer.Option(None, "--purge/--keep-remote", rich_help_panel="Dispatch & Cloud Control", help="Control remote scratch cleanup without prompting."),
    ignore_quota_warn: bool = typer.Option(False, "--ignore-quota-warn", rich_help_panel="Dispatch & Cloud Control", help="Bypass 95% Galaxy quota guard."),
    pick_flag: bool = typer.Option(False, "--pick", "-p", rich_help_panel="Interaction & Prompts", help="Open fuzzy picker for missing inputs/DB."),
    no_interactive: bool = typer.Option(False, "--no-interactive", rich_help_panel="Interaction & Prompts", help="Disable all prompts and fuzzy pickers."),
) -> None:
    """Run resource-aware metagenomic classification with Kraken2 (drop-in for `kraken2` / `gx-kraken2`)."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console

    from gx import state
    from gx.auth import AuthError, get_auth_status, make_client, retry_galaxy_call
    from gx.cache import ensure_cache_fresh, get_tool_id, resolve_db_identifier, sync_cache
    from gx.dispatch import plan_kraken2_dispatch, render_dispatch_plan
    from gx.galaxy_runner import (
        GalaxyRunError,
        build_paired_collection,
        check_quota_before_run,
        create_run_history,
        extract_and_download_report,
        extract_bracken_output,
        extract_split_reads_outputs,
        get_or_create_inputs_history,
        handle_cleanup_consent,
        poll_job_until_done,
        submit_bracken_job,
        submit_kraken2_job,
    )
    from gx.local_runner import parse_kraken2_report, render_kraken2_summary, run_local_kraken2, write_summary_tsv
    from gx.paths import get_paths
    from gx.picker import PickItem, discover_fastq_pairs, is_interactive_tty, peek_fastq_preview, pick_item
    from gx.probe import probe_system
    from gx.staging import (
        StagingError,
        ensure_gzip_staged,
        fetch_accession_via_fasterq,
        fetch_ena_urls_to_galaxy,
        resolve_ena_fastq_urls,
        upload_local_fastq_with_dedup,
        validate_paired_fastqs,
    )

    pipe_stdout = output == "-"
    console = Console(stderr=pipe_stdout)
    err_console = Console(stderr=True)
    paths = get_paths()
    paths.ensure_dirs()
    is_tty = is_interactive_tty(no_interactive=no_interactive)

    sra = sra.strip() if sra else None
    gx_id = gx_id.strip() if gx_id else None
    pos_files = list(input_files or [])
    if legacy_min_bq is not None:
        min_base_quality = legacy_min_bq

    env_threads = os.getenv("KRAKEN2_NUM_THREADS")
    if env_threads and getattr(ctx.get_parameter_source("threads"), "name", None) != "COMMANDLINE":
        try:
            threads = max(1, int(env_threads))
        except ValueError:
            pass

    dropped_cloud_flags: list[str] = []
    if getattr(ctx.get_parameter_source("threads"), "name", None) == "COMMANDLINE":
        dropped_cloud_flags.append(f"--threads {threads}")
    if memory_mapping:
        dropped_cloud_flags.append("--memory-mapping")
    if bzip2_compressed:
        dropped_cloud_flags.append("--bzip2-compressed")
    if ram:
        dropped_cloud_flags.append(f"--ram {ram}")

    if not (0.0 <= confidence <= 1.0):
        console.print("[red]Error:[/red] --confidence must be between 0.0 and 1.0.")
        raise typer.Exit(code=2)
    if min_base_quality < 0 or minimum_hit_groups < 1 or threads < 1:
        console.print("[red]Error:[/red] --threads (>=1), --min-base-quality (>=0), and --minimum-hit-groups (>=1) must be valid positive bounds.")
        raise typer.Exit(code=2)

    # Reject ambiguous or non-TTY interactive requests cleanly
    if pick_flag and not is_tty:
        console.print("[red]Error:[/red] --pick requires an interactive terminal (TTY).")
        raise typer.Exit(code=2)

    if pos_files:
        if r1 or r2 or reads or sra or gx_id:
            console.print("[red]Error:[/red] Do not mix positional read files with --r1/--r2, --reads, --sra, or --gx-id.")
            raise typer.Exit(code=2)
        if paired:
            if len(pos_files) != 2:
                console.print("[red]Error:[/red] --paired requires exactly 2 positional FASTQ files.")
                raise typer.Exit(code=2)
            r1, r2 = pos_files[0], pos_files[1]
        elif len(pos_files) == 2:
            r1, r2 = pos_files[0], pos_files[1]
        elif len(pos_files) == 1:
            reads = pos_files[0]
        else:
            console.print("[red]Error:[/red] Pass 1 file (single-end) or 2 files (paired-end).")
            raise typer.Exit(code=2)
    elif paired:
        console.print("[red]Error:[/red] --paired requires 2 positional FASTQ files (or use --r1/--r2).")
        raise typer.Exit(code=2)

    input_groups = sum([bool(r1 or r2), bool(reads), bool(sra), bool(gx_id)])
    if (r2 and not r1) or input_groups > 1:
        console.print("[red]Error:[/red] Pass exactly one input mode: --r1/--r2, --reads, --sra/--ena, or --gx-id.")
        raise typer.Exit(code=2)

    has_input = input_groups == 1
    if not has_input:
        if not is_tty:
            console.print("[red]Error:[/red] Missing input. Pass --r1/--r2, --reads, positional files, --sra, or --gx-id.")
            raise typer.Exit(code=2)
        cands = discover_fastq_pairs()
        if not cands:
            console.print("[red]Error:[/red] No FASTQ files found in current directory. Pass --sra or --r1/--r2.")
            raise typer.Exit(code=2)
        pick_items = [
            PickItem(
                value=c.sample,
                label=c.label,
                preview=f"R1: {c.r1.name}\n{peek_fastq_preview(c.r1)}" + (f"\nR2: {c.r2.name}" if c.r2 else ""),
            )
            for c in cands
        ]
        chosen_fq = pick_item(pick_items, title="Select Local FASTQ Sample")
        if not chosen_fq:
            raise typer.Exit(code=130)
        cand = next(c for c in cands if c.sample == chosen_fq.value)
        if cand.r2:
            r1, r2 = cand.r1, cand.r2
        else:
            reads = cand.r1

    input_mode = "local" if (r1 or reads) else ("ena_sra" if sra else "galaxy_id")
    local_files = [p for p in (r1, r2, reads) if p is not None]
    out_dir_hint = report.parent if report else (Path(output).parent if output and output not in {"-", "/dev/null"} else Path.cwd())
    probe = probe_system(output_dir=out_dir_hint, input_paths=local_files or None, paths=paths)

    if probe.slow_mnt_warning:
        console.print("[yellow]WSL2 Notice:[/yellow] Input sits on /mnt/ Windows drive; copy to Linux /home/ for faster compression/hashing.")

    # Auto-detect local DB directory if user passed a filesystem path (or KRAKEN2_DEFAULT_DB / KRAKEN2_DB_PATH)
    db = db or os.getenv("KRAKEN2_DEFAULT_DB") or os.getenv("KRAKEN2_DB_PATH")
    if db and local_db is None and Path(db).is_dir():
        local_db = Path(db)

    is_custom_local_db = False
    # Auto-refresh stale/empty metadata cache transparently (no manual `gx cache sync` required)
    if db is None:
        if force_local and local_db:
            is_custom_local_db = True
            db_entry = {"db_id": local_db.name, "alias": local_db.name, "est_disk_gb": None, "est_ram_gb": None, "bracken_matches": []}
        elif not is_tty:
            console.print("[red]Error:[/red] Missing --db (or KRAKEN2_DEFAULT_DB). Pass e.g. `--db standard-8`.")
            raise typer.Exit(code=2)
        else:
            try:
                db_entry = _pick_db_interactively(probe.usable_ram_gb, server=server)
            except (AuthError, requests.RequestException, OSError) as exc:
                console.print(f"[red]Error:[/red] Auto-syncing Galaxy catalog failed ({exc}).")
                raise typer.Exit(code=1)
    else:
        try:
            with console.status("Refreshing local tool & DB catalog..."):
                ensure_cache_fresh(server=server, paths=paths)
        except (AuthError, requests.RequestException, OSError):
            pass  # Fall back to cached catalog if offline
        db_entry = resolve_db_identifier(db, "kraken2", server=server, paths=paths)
        if db_entry is None and local_db and local_db.is_dir():
            is_custom_local_db = True
            local_bytes = sum(p.stat().st_size for p in local_db.rglob("*") if p.is_file())
            disk_gb = round(local_bytes / (1024**3), 4)
            db_entry = {
                "db_id": local_db.name,
                "alias": local_db.name,
                "est_disk_gb": disk_gb,
                "est_ram_gb": None,
                "bracken_matches": [],
            }
        elif db_entry is None:
            try:
                with console.status("Syncing Galaxy tool & CVMFS DB catalog..."):
                    sync_cache(server=server, with_histories=False, paths=paths)
                db_entry = resolve_db_identifier(db, "kraken2", server=server, paths=paths)
            except (AuthError, requests.RequestException, OSError) as exc:
                console.print(f"[red]Error:[/red] Database {db!r} not in cache and Galaxy sync failed ({exc}).")
                raise typer.Exit(code=1)
        if db_entry is None:
            console.print(f"[red]Error:[/red] Unknown Kraken2 database {db!r}. Run `gx cache list`.")
            raise typer.Exit(code=2)

    # Local Tier 1 FASTQ/FASTA pre-flight check (samples first 500 records in <0.5s)
    detected_read_len: int | None = None
    detected_seq_format = "fastq"
    if sra:
        sample_label = sra
    elif gx_id:
        sample_label = gx_id
    else:
        src_name = (r1 or reads).name  # type: ignore[union-attr]
        sample_label = re.sub(r"(?:[._-]R?[12](?:_001)?)?\.(?:fastq|fq|fasta|fa|fna)(?:\.(?:gz|bz2))?$", "", src_name, flags=re.IGNORECASE)
    if input_mode == "local":
        try:
            pf1, pf2 = validate_paired_fastqs(r1 or reads, r2)  # type: ignore[arg-type]
            detected_read_len = pf1.modal_read_len
            detected_seq_format = pf1.seq_format
            qual_note = f" | {pf1.phred_scale}" if pf1.seq_format == "fastq" else ""
            console.print(
                f"[green]Pre-flight OK[/green]: {pf1.read_count_sampled} {pf1.seq_format.upper()} records sampled "
                f"({pf1.compression}) | {pf1.modal_read_len} bp{qual_note}" + (" | Paired R1/R2 matched" if pf2 else "")
            )
        except StagingError as exc:
            console.print(f"[red]Pre-flight failed:[/red] {exc}")
            raise typer.Exit(code=1)

    # Pre-flight Bracken compatibility guard (Q11=A)
    selected_bracken_uuid: str | None = None
    if bracken:
        matches = db_entry.get("bracken_matches") or []
        exact = [
            m for m in matches
            if detected_read_len is None or m.get("read_length") in (None, detected_read_len)
        ]
        if exact:
            selected_bracken_uuid = str(exact[0]["id"])
        elif matches:
            selected_bracken_uuid = str(matches[0]["id"])
            console.print(
                f"[yellow]Bracken Notice:[/yellow] Read length {detected_read_len} bp differs from cached Bracken k-mer distribution "
                f"({matches[0].get('read_length')} bp)."
            )
        else:
            msg = f"Selected Kraken2 DB '{db_entry.get('alias') or db_entry['db_id']}' has no matching Bracken DB on Galaxy."
            if allow_skip_bracken:
                console.print(f"[yellow]Warning:[/yellow] {msg} Continuing with Kraken2 only.")
                bracken = False
            elif is_tty and typer.confirm(f"{msg} Run Kraken2 only instead?", default=True):
                bracken = False
            else:
                console.print(f"[red]Error:[/red] {msg} Pass --allow-skip-bracken or choose a Bracken-compatible DB (`gx cache list`).")
                raise typer.Exit(code=2)

    # Determine output path & native `--report` / `--output -` compatibility
    explicit_class_path: Path | None = None
    if report is not None:
        report_path = report
        if output is not None and output not in {"-", "/dev/null"}:
            explicit_class_path = Path(output)
            save_classifications = True
    elif output is not None and output not in {"-", "/dev/null"}:
        if Path(output).suffix.lower() == ".report":
            report_path = Path(output)
        else:
            explicit_class_path = Path(output)
            save_classifications = True
            report_path = Path(f"{sample_label}.kraken2.report")
    else:
        report_path = Path(f"{sample_label}.kraken2.report")

    is_rep_suffix = report_path.suffix.lower() in {".report", ".tsv", ".txt"}
    summary_path = report_path.with_suffix(".summary.tsv") if is_rep_suffix else Path(f"{report_path}.summary.tsv")
    bracken_path = report_path.with_suffix(".bracken.tsv") if is_rep_suffix else Path(f"{report_path}.bracken.tsv")
    class_target = explicit_class_path or (
        (report_path.with_suffix(".classifications.tsv") if is_rep_suffix else Path(f"{report_path}.classifications.tsv"))
        if save_classifications
        else None
    )
    check_targets = [report_path, summary_path] + ([bracken_path] if bracken else []) + ([class_target] if class_target else [])
    existing = [p for p in check_targets if p.exists()]
    if existing and not force_overwrite and not dry_run:
        if is_tty:
            if not typer.confirm(f"Output file(s) already exist ({', '.join(p.name for p in existing)}). Overwrite?", default=False):
                raise typer.Exit(code=130)
        else:
            err_console.print(f"[red]Error:[/red] Output exists ({existing[0]}). Pass --force to overwrite.")
            raise typer.Exit(code=2)

    from gx.auth import load_config, normalize_server_url

    target_srv = normalize_server_url(server or str(load_config(paths).get("active_server", "https://usegalaxy.eu")))
    server_host = target_srv.split("://", 1)[-1].split("/", 1)[0]

    # Run deterministic dispatch algorithm
    local_bytes = sum(p.stat().st_size for p in local_files)
    try:
        plan = plan_kraken2_dispatch(
            probe,
            db_label=str(db_entry.get("alias") or db_entry["db_id"]),
            est_disk_gb=db_entry.get("est_disk_gb"),
            est_ram_gb=db_entry.get("est_ram_gb"),
            input_mode=input_mode,
            local_input_bytes=local_bytes,
            local_db_path=local_db,
            force_cloud=force_cloud,
            force_local=force_local,
        )
    except ValueError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)
    render_dispatch_plan(plan, server_label=server_host, console=console)

    if is_custom_local_db and plan.kraken2_location == "cloud":
        err_console.print(
            f"[red]Error:[/red] Custom local DB {str(local_db)!r} is not on Galaxy CVMFS and cannot run in the cloud; "
            "install local `kraken2` (with `--force-local` if RAM allows) or choose a CVMFS DB (`gx cache list`)."
        )
        raise typer.Exit(code=2)

    if plan.should_prompt_local_faster and not dry_run:
        if is_tty:
            err_console.print(
                "[yellow]Local Run Recommended:[/yellow] This dataset/DB fits your laptop RAM "
                f"({probe.usable_ram_gb:.1f} GB usable) and would run faster locally without Galaxy queue wait "
                "(install `kraken2` + DB locally)."
            )
            if not typer.confirm("Run on Galaxy cloud anyway?", default=True):
                raise typer.Exit(code=0)
        else:
            err_console.print(
                "[dim]Note: Dataset/DB fits locally and would run faster with a local kraken2/DB; proceeding to Galaxy cloud.[/dim]"
            )

    if plan.kraken2_location == "cloud" and dropped_cloud_flags:
        tip_msg = f"Galaxy manages worker CPU & RAM automatically — dropped {', '.join(dropped_cloud_flags)}."
        if is_tty and not os.getenv("CI"):
            import time

            with err_console.status(f"[dim]{tip_msg}[/dim]"):
                time.sleep(1.1)
        else:
            err_console.print(f"[dim]{tip_msg}[/dim]")

    if dry_run:
        return

    # Local execution branch (only if user workstation fits or --force-local)
    if plan.kraken2_location == "local":
        if not (probe.local_kraken2 and local_db and local_db.exists() and (r1 or reads)):
            err_console.print(
                "[red]Error:[/red] Local execution requires a working `kraken2` binary, valid `--local-db` directory, and local FASTQ reads."
            )
            raise typer.Exit(code=2)
        if bracken:
            err_console.print("[yellow]Note:[/yellow] --bracken chaining currently runs on Galaxy cloud only; skipped in local mode.")
        run_id = uuid.uuid4().hex[:8]
        state.record_run(
            paths.state_db,
            run_id,
            "gx kraken2",
            "local",
            status="running",
            dispatch={**plan.to_dict(), "output_path": str(report_path), "sample_label": sample_label},
        )
        try:
            with err_console.status("Running Kraken2 locally..."):
                run_local_kraken2(
                    probe.local_kraken2,
                    local_db=local_db,
                    r1=r1 or reads,  # type: ignore[arg-type]
                    r2=r2,
                    report_out=report_path,
                    threads=max(1, min(threads, probe.cpu_cores)),
                    use_names=use_names,
                    confidence=confidence,
                    min_base_quality=min_base_quality,
                    minimum_hit_groups=minimum_hit_groups,
                    quick=quick,
                    memory_mapping=memory_mapping,
                    gzip_compressed=gzip_compressed,
                    use_mpa_style=use_mpa_style,
                    report_zero_counts=report_zero_counts,
                    report_minimizer_data=report_minimizer_data,
                    classifications_out=class_target,
                )
        except RuntimeError as exc:
            state.record_run(paths.state_db, run_id, "gx kraken2", "local", status="error")
            err_console.print(f"[red]Local Kraken2 failed:[/red] {exc}")
            raise typer.Exit(code=1)
        summary = parse_kraken2_report(report_path)
        write_summary_tsv(summary, summary_path)
        render_kraken2_summary(summary, sample_label=sample_label, console=console)
        state.log_step(paths.state_db, run_id, "kraken2", "local", tool_id="local_kraken2")
        state.log_step(paths.state_db, run_id, "report_summary", "local", details={"species_richness": summary.species_richness})
        state.record_run(paths.state_db, run_id, "gx kraken2", "local", status="ok")
        saved_parts = [str(report_path), str(summary_path)] + ([str(class_target)] if class_target else [])
        console.print(f"[green]Saved:[/green] {', '.join(saved_parts)}")
        if pipe_stdout and report is None:
            sys.stdout.write(report_path.read_text(encoding="utf-8"))
        return

    # Cloud execution branch on Galaxy (failover + auto-onboard in TTY if not logged in yet!)
    chosen_srv, backup_entry = _resolve_cloud_server_with_failover(
        primary_url=target_srv,
        explicit_server=server,
        auto_failover=auto_failover,
        tool_name="kraken2",
        db_arg=str(db_entry.get("alias") or db_entry["db_id"]),
        require_bracken=bracken,
        paths=paths,
        err_console=err_console,
    )
    if backup_entry is not None:
        db_entry = backup_entry
        if bracken and db_entry.get("bracken_matches"):
            selected_bracken_uuid = str(db_entry["bracken_matches"][0]["id"])
    target_srv = chosen_srv

    _maybe_confirm_non_sensitive(target_srv, input_mode, confirm_non_sensitive, is_tty, err_console)

    try:
        auth_st = get_auth_status(server=target_srv, paths=paths)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1)
    if not auth_st.api_key:
        if is_tty:
            err_console.print(f"[bold]First-time setup:[/bold] No Galaxy API key found for {auth_st.server_url}.")
            _perform_auth_login(server=auth_st.server_url, sync=False, prompt_sync=False)
            auth_st = get_auth_status(server=auth_st.server_url, paths=paths)
        else:
            err_console.print(f"[red]Not authenticated.[/red] Set GX_API_KEY or run: gx auth login --server {auth_st.server_url}")
            raise typer.Exit(code=1)

    kraken2_tid = get_tool_id("kraken2", server=auth_st.server_url, paths=paths)
    if not kraken2_tid:
        try:
            with err_console.status(f"Syncing tool IDs from {auth_st.server_url}..."):
                sync_cache(server=auth_st.server_url, with_histories=False, paths=paths)
        except (AuthError, BioBlendConnectionError, requests.RequestException) as exc:
            err_console.print(f"[red]Failed to sync tool catalog:[/red] {exc}")
            raise typer.Exit(code=1)
        kraken2_tid = get_tool_id("kraken2", server=auth_st.server_url, paths=paths)
    if not kraken2_tid:
        err_console.print(f"[red]Error:[/red] Could not resolve Kraken2 tool ID on {auth_st.server_url}.")
        raise typer.Exit(code=1)

    reminders = state.list_reminders(paths.state_db)
    if reminders:
        err_console.print(f"[yellow]Reminder:[/yellow] {len(reminders)} prior remote cleanup item(s) pending (`gx status` / `gx clean`).")

    run_id = uuid.uuid4().hex[:8]
    dispatch_meta = {
        **plan.to_dict(),
        "output_path": str(report_path),
        "sample_label": sample_label,
        "bracken_uuid": selected_bracken_uuid if bracken else None,
    }
    state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status="staging", dispatch=dispatch_meta)

    with make_client(auth_st.server_url, auth_st.api_key) as gi:
        try:
            with err_console.status("Checking quota & creating Galaxy run history..."):
                q_pct, q_nice = check_quota_before_run(gi, ignore_warn=ignore_quota_warn)
                inputs_hid = get_or_create_inputs_history(gi)
                run_hid = create_run_history(gi, run_id, "kraken2")
            if q_pct is not None and q_pct >= 80.0:
                err_console.print(f"[yellow]Quota Warning:[/yellow] {q_nice} ({q_pct:.0f}% used).")
            state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status="staging", history_id=run_hid)

            if input_mode == "local":
                state.log_step(paths.state_db, run_id, "preflight_fastq", "local", details={"read_len": detected_read_len})

            input_ref_id = ""
            is_paired = False

            if input_mode == "ena_sra":
                assert sra is not None
                with err_console.status(f"Resolving ENA FASTQ URLs for {sra}..."):
                    ena_info = resolve_ena_fastq_urls(sra)
                fetched_via_ena = False
                if ena_info:
                    err_console.print(f"[cyan]Cloud-resident ENA fetch[/cyan] ({len(ena_info['urls'])} file(s), 0 MB client upload)...")
                    try:
                        hda_ids, is_paired = fetch_ena_urls_to_galaxy(gi, run_hid, ena_info)
                        if is_paired:
                            input_ref_id = build_paired_collection(gi, run_hid, hda_ids[0], hda_ids[1], f"{sra}_paired")
                        else:
                            input_ref_id = hda_ids[0]
                        state.log_step(paths.state_db, run_id, "stage_inputs", "cloud", tool_id="POST /api/tools/fetch")
                        fetched_via_ena = True
                    except StagingError as exc:
                        err_console.print(f"[yellow]ENA URL fetch failed ({exc}); falling back to fasterq_dump...[/yellow]")
                if not fetched_via_ena:
                    fq_tid = get_tool_id("fasterq_dump", server=auth_st.server_url, paths=paths)
                    if not fq_tid:
                        raise GalaxyRunError("ENA URLs unavailable and fasterq_dump tool ID missing from cache.")
                    err_console.print(f"[cyan]Cloud-resident fasterq_dump fallback[/cyan] for {sra} (0 MB client upload)...")
                    input_ref_id, is_paired = fetch_accession_via_fasterq(gi, run_hid, sra, fq_tid)
                    state.log_step(paths.state_db, run_id, "stage_inputs", "cloud", tool_id=fq_tid)

            elif input_mode == "galaxy_id":
                assert gx_id is not None
                try:
                    col = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(gx_id))
                    input_ref_id = str(col["id"])
                    is_paired = col.get("collection_type") == "paired"
                except BioBlendConnectionError:
                    copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, gx_id, source="hda"))
                    input_ref_id = str(copied["id"])
                    is_paired = False
                state.log_step(paths.state_db, run_id, "stage_inputs", "cloud", tool_id="galaxy_dataset")

            else:
                staged_cleanup: list[Path] = []
                try:
                    up_ids: list[str] = []
                    for fpath in local_files:
                        gz_path, created = ensure_gzip_staged(fpath, paths=paths, seq_format=detected_seq_format)
                        if created:
                            staged_cleanup.append(gz_path)
                        hda_id, cached = upload_local_fastq_with_dedup(
                            gi,
                            server_url=auth_st.server_url,
                            inputs_history_id=inputs_hid,
                            local_path=gz_path,
                            display_name=gz_path.name,
                            paths=paths,
                            file_type="fasta.gz" if detected_seq_format == "fasta" else "fastqsanger.gz",
                        )
                        if cached:
                            console.print(f"[green]SHA-256 deduplication hit[/green] for {fpath.name} (0 MB uploaded).")
                        copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, hda_id, source="hda"))
                        up_ids.append(str(copied["id"]))

                    if len(up_ids) == 2:
                        input_ref_id = build_paired_collection(gi, run_hid, up_ids[0], up_ids[1], f"{sample_label}_paired")
                        is_paired = True
                    else:
                        input_ref_id = up_ids[0]
                        is_paired = False
                    state.log_step(paths.state_db, run_id, "stage_inputs", "local", tool_id="tus_upload")
                finally:
                    for tmp_gz in staged_cleanup:
                        tmp_gz.unlink(missing_ok=True)

            job_id = submit_kraken2_job(
                gi,
                history_id=run_hid,
                kraken2_tool_id=kraken2_tid,
                db_id=str(db_entry["db_id"]),
                input_ref_id=input_ref_id,
                is_paired=is_paired,
                use_names=use_names,
                confidence=confidence,
                min_base_quality=min_base_quality,
                minimum_hit_groups=minimum_hit_groups,
                quick=quick,
                split_reads=bool(classified_out or unclassified_out),
                use_mpa_style=use_mpa_style,
                report_zero_counts=report_zero_counts,
                report_minimizer_data=report_minimizer_data,
            )
            state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status="submitted", history_id=run_hid, job_id=job_id)
            console.print(f"Submitted Run [bold]{run_id}[/bold] | History: {run_hid} | Job: {job_id}")
            console.print(f"[dim]Watch live in browser: {auth_st.server_url}/histories/view?id={run_hid}[/dim]")

            poll_job_until_done(gi, run_id=run_id, job_id=job_id, history_id=run_hid, server_url=auth_st.server_url, paths=paths)
            state.log_step(paths.state_db, run_id, "kraken2", "cloud", tool_id=kraken2_tid, details={"db": db_entry["db_id"]})

            report_hda_id, per_read_id = extract_and_download_report(
                gi,
                history_id=run_hid,
                job_id=job_id,
                target_path=report_path,
                save_classifications_path=class_target,
            )
            split_saved = extract_split_reads_outputs(
                gi,
                history_id=run_hid,
                job_id=job_id,
                is_paired=is_paired,
                classified_out=classified_out,
                unclassified_out=unclassified_out,
            )

            if bracken and selected_bracken_uuid:
                bracken_tid = get_tool_id("bracken", server=auth_st.server_url, paths=paths)
                if bracken_tid:
                    b_job = submit_bracken_job(
                        gi,
                        history_id=run_hid,
                        bracken_tool_id=bracken_tid,
                        report_hda_id=report_hda_id,
                        kmer_distr_id=selected_bracken_uuid,
                    )
                    console.print(f"Chained Bracken job [cyan]{b_job}[/cyan] in same Galaxy history...")
                    poll_job_until_done(
                        gi,
                        run_id=run_id,
                        job_id=b_job,
                        history_id=run_hid,
                        server_url=auth_st.server_url,
                        paths=paths,
                        update_run_record=False,
                    )
                    extract_bracken_output(gi, history_id=run_hid, job_id=b_job, target_path=bracken_path)
                    state.log_step(paths.state_db, run_id, "bracken", "cloud", tool_id=bracken_tid)
                    console.print(f"[green]Bracken saved:[/green] {bracken_path}")

            summary = parse_kraken2_report(report_path)
            write_summary_tsv(summary, summary_path)
            render_kraken2_summary(summary, sample_label=sample_label, console=console)
            state.log_step(paths.state_db, run_id, "report_summary", "local", details={"species_richness": summary.species_richness})
            saved_parts = (
                [str(report_path), str(summary_path)]
                + ([str(class_target)] if class_target else [])
                + [str(p) for p in split_saved]
            )
            console.print(f"[green]Saved:[/green] {', '.join(saved_parts)}")
            if pipe_stdout and report is None:
                sys.stdout.write(report_path.read_text(encoding="utf-8"))

            cleanup_status = handle_cleanup_consent(
                gi,
                run_id=run_id,
                server_url=auth_st.server_url,
                history_id=run_hid,
                per_read_id=per_read_id,
                purge_flag=purge,
                no_interactive=no_interactive,
                paths=paths,
            )
            state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status=f"ok ({cleanup_status})", history_id=run_hid, job_id=job_id)

        except KeyboardInterrupt:
            state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status="aborted")
            err_console.print(f"\n[yellow]Aborted during staging.[/yellow] Run {run_id} marked aborted.")
            raise typer.Exit(code=130)
        except (GalaxyRunError, StagingError, BioBlendConnectionError, requests.RequestException) as exc:
            state.record_run(paths.state_db, run_id, "gx kraken2", auth_st.server_url, status="error")
            err_console.print(f"[red]Run failed:[/red] {exc}")
            raise typer.Exit(code=1)


@app.command(cls=_SmartCommand, rich_help_panel="Metagenomics Analysis", epilog=_METAPHLAN_EPILOG)
def metaphlan(
    ctx: typer.Context,
    input_files: Optional[list[Path]] = typer.Argument(None, help="Positional FASTQ/FASTA files (1 single-end, 2 paired)."),
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", rich_help_panel="Input Sources", help="Forward FASTQ/FASTA(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", rich_help_panel="Input Sources", help="Reverse FASTQ/FASTA(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", rich_help_panel="Input Sources", help="Single-end FASTQ/FASTA(.gz/.bz2) reads."),
    paired: bool = typer.Option(False, "--paired", rich_help_panel="Input Sources", help="Treat 2 positional files as paired-end reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", rich_help_panel="Input Sources", help="Cloud-resident ENA/SRA accession (e.g. ERR2984773)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", rich_help_panel="Input Sources", help="Existing Galaxy dataset (HDA) or paired collection ID."),
    db: Optional[str] = typer.Option(None, "--db", autocompletion=_complete_cached_dbs, rich_help_panel="Database & Outputs", help="MetaPhlAn DB alias (e.g. mpa-vjun23), Galaxy DB ID, or local DB dir."),
    output: Optional[str] = typer.Option(None, "--output", "-o", rich_help_panel="Database & Outputs", help="Profile TSV path, or '-' for pipe-safe stdout."),
    force_overwrite: bool = typer.Option(False, "--force", rich_help_panel="Database & Outputs", help="Overwrite existing local output files."),
    nproc: int = typer.Option(4, "--nproc", "--threads", "-t", rich_help_panel="MetaPhlAn Parameters", help="Threads (local runs only; auto-managed on Galaxy)."),
    ram: Optional[str] = typer.Option(None, "--ram", "--memory", hidden=True, help="Client RAM hint (ignored on Galaxy)."),
    analysis_type: str = typer.Option("rel_ab", "--analysis-type", rich_help_panel="MetaPhlAn Parameters", help="Mode: rel_ab, rel_ab_w_read_stats, clade_profiles, marker_ab_table, marker_pres_table."),
    tax_lev: str = typer.Option("a", "--tax-lev", rich_help_panel="MetaPhlAn Parameters", help="Taxonomic level: a, k, p, c, o, f, g, s, or t."),
    read_type: str = typer.Option("short", "--read-type", rich_help_panel="MetaPhlAn Parameters", help="Read type: short or long."),
    read_min_len: int = typer.Option(70, "--read-min-len", rich_help_panel="MetaPhlAn Parameters", help="Minimum read length."),
    bt2_ps: str = typer.Option("very-sensitive", "--bt2-ps", rich_help_panel="MetaPhlAn Parameters", help="Bowtie2 preset (short reads)."),
    skip_unclassified: bool = typer.Option(False, "--skip-unclassified-estimation", rich_help_panel="MetaPhlAn Parameters", help="Skip unclassified read percentage estimation."),
    profile_vsc: bool = typer.Option(False, "--profile-vsc", rich_help_panel="MetaPhlAn Parameters", help="Enable viral sequence cluster profiling."),
    dry_run: bool = typer.Option(False, "--dry-run", rich_help_panel="Dispatch & Cloud Control", help="Show local resource probe & dispatch decision without executing."),
    force_cloud: bool = typer.Option(False, "--force-cloud", rich_help_panel="Dispatch & Cloud Control", help="Force execution on Galaxy cloud."),
    force_local: bool = typer.Option(False, "--force-local", rich_help_panel="Dispatch & Cloud Control", help="Force local execution (requires local metaphlan + --local-db)."),
    local_db: Optional[Path] = typer.Option(None, "--local-db", rich_help_panel="Dispatch & Cloud Control", help="Local MetaPhlAn DB directory for --force-local / local execution."),
    server: Optional[str] = typer.Option(None, "--server", "-s", rich_help_panel="Dispatch & Cloud Control", help="Galaxy server preset or URL (pins server and disables failover)."),
    auto_failover: bool = typer.Option(True, "--auto-failover/--no-auto-failover", rich_help_panel="Dispatch & Cloud Control", help="Fail over to healthy backup usegalaxy.* servers with DB parity."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", rich_help_panel="Dispatch & Cloud Control", help="Confirm local reads contain no protected human PII before public upload."),
    purge: Optional[bool] = typer.Option(None, "--purge/--keep-remote", rich_help_panel="Dispatch & Cloud Control", help="Control remote SAM/mapout scratch cleanup without prompting."),
    ignore_quota_warn: bool = typer.Option(False, "--ignore-quota-warn", rich_help_panel="Dispatch & Cloud Control", help="Bypass 95% Galaxy quota guard."),
    no_interactive: bool = typer.Option(False, "--no-interactive", rich_help_panel="Interaction & Prompts", help="Disable all prompts and fuzzy pickers."),
) -> None:
    """Run resource-aware metagenomic profiling with MetaPhlAn 4 (`gx metaphlan` / `gx-metaphlan`)."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console

    from gx import state
    from gx.auth import AuthError, get_auth_status, load_config, make_client, normalize_server_url, retry_galaxy_call
    from gx.cache import ensure_cache_fresh, get_tool_id, resolve_db_identifier, sync_cache
    from gx.dispatch import plan_metaphlan_dispatch, render_dispatch_plan
    from gx.galaxy_runner import (
        GalaxyRunError,
        check_quota_before_run,
        create_run_history,
        extract_metaphlan_output,
        get_or_create_inputs_history,
        handle_cleanup_consent,
        poll_job_until_done,
        submit_metaphlan_job,
    )
    from gx.local_runner import (
        parse_metaphlan_profile,
        render_metaphlan_summary,
        run_local_metaphlan,
        write_metaphlan_summary_tsv,
    )
    from gx.paths import get_paths
    from gx.picker import is_interactive_tty
    from gx.probe import probe_system
    from gx.staging import (
        StagingError,
        ensure_gzip_staged,
        fetch_accession_via_fasterq,
        fetch_ena_urls_to_galaxy,
        resolve_ena_fastq_urls,
        upload_local_fastq_with_dedup,
        validate_paired_fastqs,
    )

    pipe_stdout = output == "-"
    console = Console(stderr=pipe_stdout)
    err_console = Console(stderr=True)
    paths = get_paths()
    paths.ensure_dirs()
    is_tty = is_interactive_tty(no_interactive=no_interactive)

    valid_analysis = {"rel_ab", "rel_ab_w_read_stats", "clade_profiles", "marker_ab_table", "marker_pres_table"}
    if analysis_type not in valid_analysis:
        err_console.print(f"[red]Error:[/red] --analysis-type must be one of: {', '.join(sorted(valid_analysis))}.")
        raise typer.Exit(code=2)
    if tax_lev not in {"a", "k", "p", "c", "o", "f", "g", "s", "t"}:
        err_console.print("[red]Error:[/red] --tax-lev must be one of: a, k, p, c, o, f, g, s, t.")
        raise typer.Exit(code=2)
    if read_type not in {"short", "long"} or read_min_len < 1 or nproc < 1:
        err_console.print("[red]Error:[/red] Invalid --read-type, --read-min-len (>=1), or --nproc (>=1).")
        raise typer.Exit(code=2)

    sra = sra.strip() if sra else None
    gx_id = gx_id.strip() if gx_id else None
    pos_files = list(input_files or [])
    dropped_cloud_flags: list[str] = []
    if getattr(ctx.get_parameter_source("nproc"), "name", None) == "COMMANDLINE":
        dropped_cloud_flags.append(f"--nproc {nproc}")
    if ram:
        dropped_cloud_flags.append(f"--ram {ram}")

    if pos_files:
        if r1 or r2 or reads or sra or gx_id:
            err_console.print("[red]Error:[/red] Do not mix positional files with --r1/--r2, --reads, --sra, or --gx-id.")
            raise typer.Exit(code=2)
        if paired:
            if len(pos_files) != 2:
                err_console.print("[red]Error:[/red] --paired requires exactly 2 positional files.")
                raise typer.Exit(code=2)
            r1, r2 = pos_files[0], pos_files[1]
        elif len(pos_files) == 2:
            r1, r2 = pos_files[0], pos_files[1]
        elif len(pos_files) == 1:
            reads = pos_files[0]
        else:
            err_console.print("[red]Error:[/red] Pass 1 file (single-end) or 2 files (paired-end).")
            raise typer.Exit(code=2)
    elif paired:
        err_console.print("[red]Error:[/red] --paired requires 2 positional files (or use --r1/--r2).")
        raise typer.Exit(code=2)

    input_groups = sum([bool(r1 or r2), bool(reads), bool(sra), bool(gx_id)])
    if (r2 and not r1) or input_groups != 1:
        err_console.print("[red]Error:[/red] Pass exactly one input mode: --r1/--r2, --reads, positional files, --sra/--ena, or --gx-id.")
        raise typer.Exit(code=2)

    input_mode = "local" if (r1 or reads) else ("ena_sra" if sra else "galaxy_id")
    local_files = [p for p in (r1, r2, reads) if p is not None]
    out_dir_hint = Path(output).parent if output and output not in {"-", "/dev/null"} else Path.cwd()
    probe = probe_system(output_dir=out_dir_hint, input_paths=local_files or None, paths=paths)

    if db and local_db is None and Path(db).is_dir():
        local_db = Path(db)

    is_custom_local_db = False
    if db is None:
        if force_local and local_db:
            is_custom_local_db = True
            db_entry: dict | None = {"db_id": local_db.name, "alias": local_db.name, "est_disk_gb": None, "est_ram_gb": None}
        else:
            err_console.print("[red]Error:[/red] Missing --db (e.g. `--db mpa-vjun23`). Run `gx cache list --tool metaphlan`.")
            raise typer.Exit(code=2)
    else:
        try:
            with err_console.status("Refreshing local tool & DB catalog..."):
                ensure_cache_fresh(server=server, paths=paths)
        except (AuthError, requests.RequestException, OSError):
            pass
        db_entry = resolve_db_identifier(db, "metaphlan", server=server, paths=paths)
        if db_entry is None and local_db and local_db.is_dir():
            is_custom_local_db = True
            local_bytes_db = sum(p.stat().st_size for p in local_db.rglob("*") if p.is_file())
            db_entry = {"db_id": local_db.name, "alias": local_db.name, "est_disk_gb": round(local_bytes_db / (1024**3), 4), "est_ram_gb": None}
        elif db_entry is None:
            try:
                with err_console.status("Syncing Galaxy tool & CVMFS DB catalog..."):
                    sync_cache(server=server, with_histories=False, paths=paths)
                db_entry = resolve_db_identifier(db, "metaphlan", server=server, paths=paths)
            except (AuthError, requests.RequestException, OSError) as exc:
                err_console.print(f"[red]Error:[/red] MetaPhlAn DB {db!r} not in cache and sync failed ({exc}).")
                raise typer.Exit(code=1)
        if db_entry is None:
            err_console.print(f"[red]Error:[/red] Unknown MetaPhlAn DB {db!r}. Run `gx cache list --tool metaphlan`.")
            raise typer.Exit(code=2)

    detected_seq_format = "fastq"
    if sra:
        sample_label = sra
    elif gx_id:
        sample_label = gx_id
    else:
        src_name = (r1 or reads).name  # type: ignore[union-attr]
        sample_label = re.sub(r"(?:[._-]R?[12](?:_001)?)?\.(?:fastq|fq|fasta|fa|fna)(?:\.(?:gz|bz2))?$", "", src_name, flags=re.IGNORECASE)

    if input_mode == "local":
        try:
            pf1, pf2 = validate_paired_fastqs(r1 or reads, r2)  # type: ignore[arg-type]
            detected_seq_format = pf1.seq_format
            console.print(
                f"[green]Pre-flight OK[/green]: {pf1.read_count_sampled} {pf1.seq_format.upper()} records sampled "
                f"({pf1.compression}) | {pf1.modal_read_len} bp" + (" | Paired R1/R2 matched" if pf2 else "")
            )
        except StagingError as exc:
            err_console.print(f"[red]Pre-flight failed:[/red] {exc}")
            raise typer.Exit(code=1)

    profile_path = Path(output) if output and output not in {"-", "/dev/null"} else Path(f"{sample_label}.metaphlan.tsv")
    summary_path = profile_path.with_suffix(".summary.tsv") if profile_path.suffix.lower() in {".tsv", ".txt"} else Path(f"{profile_path}.summary.tsv")
    existing = [p for p in (profile_path, summary_path) if p.exists()]
    if existing and not force_overwrite and not dry_run:
        if is_tty:
            if not typer.confirm(f"Output file(s) already exist ({', '.join(p.name for p in existing)}). Overwrite?", default=False):
                raise typer.Exit(code=130)
        else:
            err_console.print(f"[red]Error:[/red] Output exists ({existing[0]}). Pass --force to overwrite.")
            raise typer.Exit(code=2)

    target_srv = normalize_server_url(server or str(load_config(paths).get("active_server", "https://usegalaxy.eu")))
    server_host = target_srv.split("://", 1)[-1].split("/", 1)[0]
    local_bytes = sum(p.stat().st_size for p in local_files)
    try:
        plan = plan_metaphlan_dispatch(
            probe,
            db_label=str(db_entry.get("alias") or db_entry["db_id"]),
            est_disk_gb=db_entry.get("est_disk_gb"),
            est_ram_gb=db_entry.get("est_ram_gb"),
            input_mode=input_mode,
            local_input_bytes=local_bytes,
            local_db_path=local_db,
            force_cloud=force_cloud,
            force_local=force_local,
        )
    except ValueError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)
    render_dispatch_plan(plan, server_label=server_host, console=console)

    if is_custom_local_db and plan.tool_location == "cloud":
        err_console.print(
            f"[red]Error:[/red] Custom local DB {str(local_db)!r} is not on Galaxy CVMFS; "
            "install local `metaphlan` or choose a CVMFS DB (`gx cache list --tool metaphlan`)."
        )
        raise typer.Exit(code=2)

    if plan.should_prompt_local_faster and not dry_run:
        if is_tty:
            err_console.print(
                f"[yellow]Local Run Recommended:[/yellow] Fits your RAM ({probe.usable_ram_gb:.1f} GB usable) "
                "and would run faster locally if `metaphlan` + DB are installed."
            )
            if not typer.confirm("Run on Galaxy cloud anyway?", default=True):
                raise typer.Exit(code=0)

    if plan.tool_location == "cloud" and dropped_cloud_flags:
        err_console.print(f"[dim]Galaxy manages worker CPU & RAM automatically — dropped {', '.join(dropped_cloud_flags)}.[/dim]")

    if dry_run:
        return

    if plan.tool_location == "local":
        if not (probe.local_metaphlan and (r1 or reads)):
            err_console.print("[red]Error:[/red] Local execution requires `metaphlan` binary and local reads.")
            raise typer.Exit(code=2)
        run_id = uuid.uuid4().hex[:8]
        state.record_run(
            paths.state_db,
            run_id,
            "gx metaphlan",
            "local",
            status="running",
            dispatch={**plan.to_dict(), "output_path": str(profile_path), "sample_label": sample_label},
        )
        try:
            with err_console.status("Running MetaPhlAn 4 locally..."):
                run_local_metaphlan(
                    probe.local_metaphlan,
                    r1=r1 or reads,  # type: ignore[arg-type]
                    r2=r2,
                    output_path=profile_path,
                    db_dir=local_db,
                    nproc=max(1, min(nproc, probe.cpu_cores)),
                    analysis_type=analysis_type,
                    tax_lev=tax_lev,
                    read_min_len=read_min_len,
                    bt2_ps=bt2_ps,
                    skip_unclassified=skip_unclassified,
                )
        except RuntimeError as exc:
            state.record_run(paths.state_db, run_id, "gx metaphlan", "local", status="error")
            err_console.print(f"[red]Local MetaPhlAn failed:[/red] {exc}")
            raise typer.Exit(code=1)
        summary = parse_metaphlan_profile(profile_path)
        write_metaphlan_summary_tsv(summary, summary_path)
        render_metaphlan_summary(summary, sample_label=sample_label, console=console)
        state.record_run(paths.state_db, run_id, "gx metaphlan", "local", status="ok")
        console.print(f"[green]Saved:[/green] {profile_path}, {summary_path}")
        if pipe_stdout:
            sys.stdout.write(profile_path.read_text(encoding="utf-8"))
        return

    chosen_srv, backup_entry = _resolve_cloud_server_with_failover(
        primary_url=target_srv,
        explicit_server=server,
        auto_failover=auto_failover,
        tool_name="metaphlan",
        db_arg=str(db_entry.get("alias") or db_entry["db_id"]),
        require_bracken=False,
        paths=paths,
        err_console=err_console,
    )
    if backup_entry is not None:
        db_entry = backup_entry
    target_srv = chosen_srv

    _maybe_confirm_non_sensitive(target_srv, input_mode, confirm_non_sensitive, is_tty, err_console)

    try:
        auth_st = get_auth_status(server=target_srv, paths=paths)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1)
    if not auth_st.api_key:
        if is_tty:
            err_console.print(f"[bold]First-time setup:[/bold] No Galaxy API key found for {auth_st.server_url}.")
            _perform_auth_login(server=auth_st.server_url, sync=False, prompt_sync=False)
            auth_st = get_auth_status(server=auth_st.server_url, paths=paths)
        else:
            err_console.print(f"[red]Not authenticated.[/red] Set GX_API_KEY or run: gx auth login --server {auth_st.server_url}")
            raise typer.Exit(code=1)

    mpa_tid = get_tool_id("metaphlan", server=auth_st.server_url, paths=paths)
    if not mpa_tid:
        try:
            with err_console.status(f"Syncing tool IDs from {auth_st.server_url}..."):
                sync_cache(server=auth_st.server_url, with_histories=False, paths=paths)
        except (AuthError, BioBlendConnectionError, requests.RequestException) as exc:
            err_console.print(f"[red]Failed to sync tool catalog:[/red] {exc}")
            raise typer.Exit(code=1)
        mpa_tid = get_tool_id("metaphlan", server=auth_st.server_url, paths=paths)
    if not mpa_tid:
        err_console.print(f"[red]Error:[/red] Could not resolve MetaPhlAn tool ID on {auth_st.server_url}.")
        raise typer.Exit(code=1)

    run_id = uuid.uuid4().hex[:8]
    state.record_run(
        paths.state_db,
        run_id,
        "gx metaphlan",
        auth_st.server_url,
        status="staging",
        dispatch={**plan.to_dict(), "output_path": str(profile_path), "sample_label": sample_label},
    )

    with make_client(auth_st.server_url, auth_st.api_key) as gi:
        try:
            with err_console.status("Checking quota & creating Galaxy run history..."):
                q_pct, q_nice = check_quota_before_run(gi, ignore_warn=ignore_quota_warn)
                inputs_hid = get_or_create_inputs_history(gi)
                run_hid = create_run_history(gi, run_id, "metaphlan")
            if q_pct is not None and q_pct >= 80.0:
                err_console.print(f"[yellow]Quota Warning:[/yellow] {q_nice} ({q_pct:.0f}% used).")
            state.record_run(paths.state_db, run_id, "gx metaphlan", auth_st.server_url, status="staging", history_id=run_hid)

            input_ref_id = ""
            input_r2_id: str | None = None
            is_paired_col = False

            if input_mode == "ena_sra":
                assert sra is not None
                with err_console.status(f"Resolving ENA FASTQ URLs for {sra}..."):
                    ena_info = resolve_ena_fastq_urls(sra)
                fetched_via_ena = False
                if ena_info:
                    try:
                        hda_ids, is_paired = fetch_ena_urls_to_galaxy(gi, run_hid, ena_info)
                        input_ref_id = hda_ids[0]
                        input_r2_id = hda_ids[1] if is_paired else None
                        fetched_via_ena = True
                    except StagingError as exc:
                        err_console.print(f"[yellow]ENA URL fetch failed ({exc}); falling back to fasterq_dump...[/yellow]")
                if not fetched_via_ena:
                    fq_tid = get_tool_id("fasterq_dump", server=auth_st.server_url, paths=paths)
                    if not fq_tid:
                        raise GalaxyRunError("ENA URLs unavailable and fasterq_dump tool ID missing from cache.")
                    input_ref_id, is_paired_col = fetch_accession_via_fasterq(gi, run_hid, sra, fq_tid)
            elif input_mode == "galaxy_id":
                assert gx_id is not None
                try:
                    col = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(gx_id))
                    input_ref_id = str(col["id"])
                    is_paired_col = col.get("collection_type") == "paired"
                except BioBlendConnectionError:
                    copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, gx_id, source="hda"))
                    input_ref_id = str(copied["id"])
            else:
                staged_cleanup: list[Path] = []
                try:
                    up_ids: list[str] = []
                    for fpath in local_files:
                        gz_path, created = ensure_gzip_staged(fpath, paths=paths, seq_format=detected_seq_format)
                        if created:
                            staged_cleanup.append(gz_path)
                        hda_id, cached = upload_local_fastq_with_dedup(
                            gi,
                            server_url=auth_st.server_url,
                            inputs_history_id=inputs_hid,
                            local_path=gz_path,
                            display_name=gz_path.name,
                            paths=paths,
                            file_type="fasta.gz" if detected_seq_format == "fasta" else "fastqsanger.gz",
                        )
                        if cached:
                            console.print(f"[green]SHA-256 deduplication hit[/green] for {fpath.name} (0 MB uploaded).")
                        copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, hda_id, source="hda"))
                        up_ids.append(str(copied["id"]))
                    input_ref_id = up_ids[0]
                    input_r2_id = up_ids[1] if len(up_ids) == 2 else None
                finally:
                    for tmp_gz in staged_cleanup:
                        tmp_gz.unlink(missing_ok=True)

            job_id = submit_metaphlan_job(
                gi,
                history_id=run_hid,
                metaphlan_tool_id=mpa_tid,
                db_id=str(db_entry["db_id"]),
                input_ref_id=input_ref_id,
                input_r2_id=input_r2_id,
                is_paired_collection=is_paired_col,
                sample_id=sample_label,
                analysis_type=analysis_type,
                tax_lev=tax_lev,
                read_type=read_type,
                read_min_len=read_min_len,
                bt2_ps=bt2_ps,
                profile_vsc=profile_vsc,
                skip_unclassified=skip_unclassified,
            )
            state.record_run(paths.state_db, run_id, "gx metaphlan", auth_st.server_url, status="submitted", history_id=run_hid, job_id=job_id)
            console.print(f"Submitted Run [bold]{run_id}[/bold] | History: {run_hid} | Job: {job_id}")
            console.print(f"[dim]Watch live in browser: {auth_st.server_url}/histories/view?id={run_hid}[/dim]")

            poll_job_until_done(
                gi,
                run_id=run_id,
                job_id=job_id,
                history_id=run_hid,
                server_url=auth_st.server_url,
                paths=paths,
                command_label="gx metaphlan",
            )
            state.log_step(paths.state_db, run_id, "metaphlan", "cloud", tool_id=mpa_tid, details={"db": db_entry["db_id"]})

            _, scratch_ids = extract_metaphlan_output(gi, history_id=run_hid, job_id=job_id, target_path=profile_path)
            summary = parse_metaphlan_profile(profile_path)
            write_metaphlan_summary_tsv(summary, summary_path)
            render_metaphlan_summary(summary, sample_label=sample_label, console=console)
            console.print(f"[green]Saved:[/green] {profile_path}, {summary_path}")
            if pipe_stdout:
                sys.stdout.write(profile_path.read_text(encoding="utf-8"))

            cleanup_status = handle_cleanup_consent(
                gi,
                run_id=run_id,
                server_url=auth_st.server_url,
                history_id=run_hid,
                per_read_id=scratch_ids[0] if scratch_ids else None,
                extra_dataset_ids=scratch_ids[1:],
                purge_flag=purge,
                no_interactive=no_interactive,
                paths=paths,
                label="MetaPhlAn SAM/mapout scratch files",
            )
            state.record_run(paths.state_db, run_id, "gx metaphlan", auth_st.server_url, status=f"ok ({cleanup_status})", history_id=run_hid, job_id=job_id)
        except KeyboardInterrupt:
            state.record_run(paths.state_db, run_id, "gx metaphlan", auth_st.server_url, status="aborted")
            err_console.print(f"\n[yellow]Aborted during staging.[/yellow] Run {run_id} marked aborted.")
            raise typer.Exit(code=130)
        except (GalaxyRunError, StagingError, BioBlendConnectionError, requests.RequestException) as exc:
            state.record_run(paths.state_db, run_id, "gx metaphlan", auth_st.server_url, status="error")
            err_console.print(f"[red]Run failed:[/red] {exc}")
            raise typer.Exit(code=1)


def _format_age(created_at: int | float | str | None) -> str:
    if created_at is None:
        return "-"
    import time

    try:
        secs = max(0, int(time.time() - float(created_at)))
    except (TypeError, ValueError):
        return "-"
    if secs < 60:
        return f"{secs}s ago"
    if secs < 3600:
        return f"{secs // 60}m ago"
    if secs < 86400:
        return f"{secs // 3600}h ago"
    return f"{secs // 86400}d ago"


@app.command(rich_help_panel="Cloud Lifecycle & Auth")
def status(
    limit: int = typer.Option(15, "--limit", "-n", help="Max recent runs to display."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Filter runs by Galaxy server preset or URL."),
    live: bool = typer.Option(False, "--live", "-l", help="Query Galaxy API for current state of active runs."),
    as_json: bool = typer.Option(False, "--json", help="Print JSON output for scripts."),
) -> None:
    """List recent runs, detachable jobs, live remote states, and pending cleanup reminders."""
    from rich.console import Console
    from rich.table import Table

    from gx import state
    from gx.auth import AuthError, get_auth_status, make_client, normalize_server_url, retry_galaxy_call
    from gx.paths import get_paths

    console = Console()
    paths = get_paths()
    runs = state.list_runs(paths.state_db, limit=limit)
    if server:
        try:
            srv_norm = normalize_server_url(server)
        except AuthError as exc:
            Console(stderr=True).print(f"[red]Error:[/red] {exc}")
            raise typer.Exit(code=2)
        runs = [r for r in runs if r.get("server_url") == srv_norm]

    live_urls: dict[str, str] = {}
    if live and runs:
        active_states = {"submitted", "running", "queued", "new", "detached"}
        by_server: dict[str, list[dict[str, object]]] = {}
        for r in runs:
            if str(r.get("status")) in active_states and r.get("job_id") and str(r.get("server_url", "")).startswith("http"):
                by_server.setdefault(str(r["server_url"]), []).append(r)
        for srv_url, srv_runs in by_server.items():
            try:
                st_auth = get_auth_status(server=srv_url, paths=paths)
                if not st_auth.api_key:
                    continue
                with Console(stderr=True).status(f"Checking live Galaxy job status on {srv_url}..."):
                    with make_client(srv_url, st_auth.api_key) as gi:
                        for r in srv_runs:
                            try:
                                job = retry_galaxy_call(lambda _jid=str(r["job_id"]): gi.jobs.show_job(_jid))
                                new_st = str(job.get("state") or r["status"])
                                r["status"] = new_st
                                live_urls[str(r["run_id"])] = f"{srv_url}/histories/view?id={r['history_id']}"
                                state.record_run(
                                    paths.state_db,
                                    str(r["run_id"]),
                                    str(r["command"]),
                                    srv_url,
                                    status=new_st,
                                    history_id=str(r["history_id"]) if r.get("history_id") else None,
                                    job_id=str(r["job_id"]),
                                )
                            except Exception:
                                pass
            except AuthError:
                pass

    reminders = state.list_reminders(paths.state_db)
    if as_json:
        typer.echo(json.dumps({"runs": runs, "reminders": reminders, "live_urls": live_urls}, indent=2))
        return

    if not runs:
        console.print("No recorded runs yet.")
    else:
        table = Table()
        table.add_column("Run ID", style="cyan", no_wrap=True)
        table.add_column("Sample")
        table.add_column("DB", no_wrap=True)
        table.add_column("Mode", justify="center", no_wrap=True)
        table.add_column("Status", no_wrap=True)
        table.add_column("Age", justify="right", no_wrap=True)
        table.add_column("History")
        table.add_column("Job")
        detachable: list[str] = []
        for r in runs:
            meta = json.loads(r.get("dispatch_json") or "{}")
            sample = str(meta.get("sample_label") or r["command"])
            target_db = str(meta.get("target_db") or "-")
            mode = "-"
            for st_item in meta.get("steps") or []:
                if st_item.get("step") == "kraken2":
                    mode = str(st_item.get("location") or "-")
                    break
            st_val = str(r["status"])
            if st_val in {"submitted", "running", "queued", "new", "detached"} and r.get("job_id"):
                detachable.append(r["run_id"])
            table.add_row(
                r["run_id"],
                sample[:28],
                target_db[:18],
                mode,
                st_val,
                _format_age(r.get("created_at")),
                r["history_id"] or "-",
                r["job_id"] or "-",
            )
        console.print(table)
        if detachable:
            tip = f"gx attach {detachable[0]}"
            url_note = f" | {live_urls[detachable[0]]}" if detachable[0] in live_urls else ""
            console.print(f"[dim]Reconnect: {tip}{url_note}[/dim]")

    if reminders:
        console.print("\n[bold yellow]Pending Cleanup Reminders:[/bold yellow]")
        for rem in reminders:
            console.print(f"  - [{rem['run_id']}] {rem['message']}")
        console.print("[dim]Run `gx clean --reminded` to purge finished remote histories.[/dim]")


@app.command(rich_help_panel="Cloud Lifecycle & Auth")
def attach(
    run_id: str = typer.Argument(..., help="Run ID to reconnect to (from `gx status`)."),
    output: Optional[Path] = typer.Option(None, "--output", "-o", help="Override output report path."),
    force_overwrite: bool = typer.Option(False, "--force", help="Overwrite existing local output files."),
    save_classifications: bool = typer.Option(False, "--save-read-classifications", help="Also download multi-GB per-read classifications."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
    purge: Optional[bool] = typer.Option(None, "--purge/--keep-remote", help="Control remote cleanup."),
) -> None:
    """Reconnect to a detached Galaxy run, download report, and summarize locally."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console

    from gx import state
    from gx.auth import AuthError, get_auth_status, make_client
    from gx.cache import get_tool_id
    from gx.galaxy_runner import (
        GalaxyRunError,
        extract_and_download_report,
        extract_bracken_output,
        handle_cleanup_consent,
        poll_job_until_done,
        submit_bracken_job,
    )
    from gx.local_runner import parse_kraken2_report, render_kraken2_summary, write_summary_tsv
    from gx.paths import get_paths
    from gx.picker import is_interactive_tty

    console = Console()
    err_console = Console(stderr=True)
    paths = get_paths()
    run = state.get_run(paths.state_db, run_id)
    if not run or not run.get("job_id") or not run.get("history_id"):
        err_console.print(f"[red]Error:[/red] Run {run_id!r} not found or has no active Galaxy job.")
        raise typer.Exit(code=1)

    dispatch_meta = json.loads(run["dispatch_json"] or "{}")
    target_path = output or Path(dispatch_meta.get("output_path") or f"{run_id}.kraken2.report")
    is_rep_suffix = target_path.suffix.lower() in {".report", ".tsv", ".txt"}
    summary_path = target_path.with_suffix(".summary.tsv") if is_rep_suffix else Path(f"{target_path}.summary.tsv")
    bracken_path = target_path.with_suffix(".bracken.tsv") if is_rep_suffix else Path(f"{target_path}.bracken.tsv")
    bracken_uuid = dispatch_meta.get("bracken_uuid")
    sample_label = str(dispatch_meta.get("sample_label") or run_id)
    is_tty = is_interactive_tty(no_interactive=no_interactive)

    class_path = (
        (target_path.with_suffix(".classifications.tsv") if is_rep_suffix else Path(f"{target_path}.classifications.tsv"))
        if save_classifications
        else None
    )
    check_targets = [target_path, summary_path] + ([bracken_path] if bracken_uuid else []) + ([class_path] if class_path else [])
    existing = [p for p in check_targets if p.exists()]
    if existing and not force_overwrite:
        if is_tty and typer.confirm(f"Output file(s) already exist ({', '.join(p.name for p in existing)}). Overwrite?", default=False):
            pass
        elif not is_tty:
            err_console.print(f"[red]Error:[/red] Output exists ({existing[0]}). Pass --force to overwrite.")
            raise typer.Exit(code=2)
        else:
            raise typer.Exit(code=130)

    try:
        auth_st = get_auth_status(server=run["server_url"], paths=paths)
        if not auth_st.api_key:
            raise AuthError("Missing API key. Run: gx auth login")
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1)

    with make_client(auth_st.server_url, auth_st.api_key) as gi:
        try:
            poll_job_until_done(
                gi,
                run_id=run_id,
                job_id=str(run["job_id"]),
                history_id=str(run["history_id"]),
                server_url=auth_st.server_url,
                paths=paths,
            )
            report_hda_id, per_read_id = extract_and_download_report(
                gi,
                history_id=str(run["history_id"]),
                job_id=str(run["job_id"]),
                target_path=target_path,
                save_classifications_path=class_path,
            )

            if bracken_uuid:
                bracken_tid = get_tool_id("bracken", server=auth_st.server_url, paths=paths)
                if bracken_tid:
                    b_job = dispatch_meta.get("bracken_job_id")
                    if not b_job:
                        b_job = submit_bracken_job(
                            gi,
                            history_id=str(run["history_id"]),
                            bracken_tool_id=bracken_tid,
                            report_hda_id=report_hda_id,
                            kmer_distr_id=str(bracken_uuid),
                        )
                        dispatch_meta["bracken_job_id"] = b_job
                        state.record_run(
                            paths.state_db,
                            run_id,
                            run["command"],
                            auth_st.server_url,
                            status="running",
                            history_id=str(run["history_id"]),
                            job_id=str(run["job_id"]),
                            dispatch=dispatch_meta,
                        )
                    err_console.print(f"Chained Bracken job [cyan]{b_job}[/cyan] in same Galaxy history...")
                    poll_job_until_done(
                        gi,
                        run_id=run_id,
                        job_id=str(b_job),
                        history_id=str(run["history_id"]),
                        server_url=auth_st.server_url,
                        paths=paths,
                        update_run_record=False,
                    )
                    extract_bracken_output(gi, history_id=str(run["history_id"]), job_id=str(b_job), target_path=bracken_path)
                    console.print(f"[green]Bracken saved:[/green] {bracken_path}")

            summary = parse_kraken2_report(target_path)
            write_summary_tsv(summary, summary_path)
            render_kraken2_summary(summary, sample_label=sample_label)
            saved_parts = [str(target_path), str(summary_path)] + ([str(class_path)] if class_path else [])
            console.print(f"[green]Saved:[/green] {', '.join(saved_parts)}")

            cleanup_status = handle_cleanup_consent(
                gi,
                run_id=run_id,
                server_url=auth_st.server_url,
                history_id=str(run["history_id"]),
                per_read_id=per_read_id,
                purge_flag=purge,
                no_interactive=no_interactive,
                paths=paths,
            )
            state.record_run(paths.state_db, run_id, run["command"], auth_st.server_url, status=f"ok ({cleanup_status})")
        except (GalaxyRunError, BioBlendConnectionError, requests.RequestException) as exc:
            state.record_run(paths.state_db, run_id, run["command"], auth_st.server_url, status="error")
            err_console.print(f"[red]Attach failed:[/red] {exc}")
            raise typer.Exit(code=1)


@app.command(rich_help_panel="Cloud Lifecycle & Auth")
def clean(
    run_id: Optional[str] = typer.Argument(None, help="Optional specific Run ID to purge."),
    failed: bool = typer.Option(False, "--failed", help="Target failed gx-run-* histories."),
    reminded: bool = typer.Option(False, "--reminded", help="Target histories with pending cleanup reminders."),
    yes: bool = typer.Option(False, "--yes", "-y", help="Confirm remote purge non-interactively."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable interactive prompts."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
) -> None:
    """List and purge remote gx-run-* histories on Galaxy with explicit consent."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console

    from gx import state
    from gx.auth import AuthError, get_auth_status, make_client, retry_galaxy_call
    from gx.paths import get_paths
    from gx.picker import is_interactive_tty

    console = Console()
    err_console = Console(stderr=True)
    paths = get_paths()
    try:
        auth_st = get_auth_status(server=server, paths=paths)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)
    if not auth_st.api_key:
        err_console.print("[red]Not authenticated.[/red] Run: gx auth login")
        raise typer.Exit(code=1)

    runs = state.list_runs(paths.state_db, limit=1000)
    failed_hids = {r["history_id"] for r in runs if r["status"] in {"error", "aborted", "staging"} and r["history_id"]}
    reminded_hids = {rem["history_id"] for rem in state.list_reminders(paths.state_db) if rem.get("history_id")}
    target_run_hid: str | None = None
    if run_id:
        run = state.get_run(paths.state_db, run_id)
        if not run or not run.get("history_id"):
            err_console.print(f"[red]Error:[/red] Run {run_id!r} not found or has no Galaxy history.")
            raise typer.Exit(code=1)
        target_run_hid = str(run["history_id"])

    try:
        with make_client(auth_st.server_url, auth_st.api_key) as gi:
            with err_console.status(f"Listing remote gx-run-* histories on {auth_st.server_url}..."):
                histories = retry_galaxy_call(lambda: gi.histories.get_histories(deleted=False))
            targets = [
                h for h in histories
                if str(h.get("name", "")).startswith("gx-run-")
                and (not failed or str(h["id"]) in failed_hids)
                and (not reminded or str(h["id"]) in reminded_hids)
                and (not target_run_hid or str(h["id"]) == target_run_hid)
            ]
            if not targets:
                console.print("No matching remote gx-run-* histories found.")
                return

            console.print(f"Found {len(targets)} remote history/histories to purge:")
            for h in targets:
                updated = str(h.get("update_time") or "")[:10]
                age_note = f" | updated {updated}" if updated else ""
                console.print(f"  - {h['name']} ({h['id']}{age_note})")

            if not yes:
                if not is_interactive_tty(no_interactive=no_interactive):
                    err_console.print("[red]Error:[/red] Pass --yes in non-interactive mode to purge remote histories.")
                    raise typer.Exit(code=2)
                if not typer.confirm("Permanently purge these remote histories (`purge=True`)?", default=False):
                    raise typer.Exit(code=130)

            purged_hids: list[str] = []
            with err_console.status(f"Purging {len(targets)} remote history/histories..."):
                for h in targets:
                    hid = str(h["id"])
                    retry_galaxy_call(lambda _hid=hid: gi.histories.delete_history(_hid, purge=True))
                    purged_hids.append(hid)
            with state.connect_state(paths.state_db) as conn:
                for hid in purged_hids:
                    conn.execute("DELETE FROM reminders WHERE server_url = ? AND history_id = ?", (auth_st.server_url, hid))
            console.print(f"[green]Purged {len(purged_hids)} remote history/histories.[/green]")
    except (BioBlendConnectionError, requests.RequestException) as exc:
        err_console.print(f"[red]Clean failed:[/red] {exc}")
        raise typer.Exit(code=1)


def _resolve_pipeline_dbs(
    *,
    server_url: str,
    steps: tuple[str, ...],
    kraken2_db: str | None = None,
    metaphlan_db: str | None = None,
    humann_nuc_db: str | None = None,
    humann_prot_db: str | None = None,
    paths: object,
) -> tuple[dict[str, str], dict[str, float | None], dict[str, float | None]]:
    """Resolve required CVMFS DB IDs and footprints per step on server_url."""
    from gx.cache import list_cached_databases, resolve_db_identifier

    db_ids: dict[str, str] = {}
    disks: dict[str, float | None] = {}
    rams: dict[str, float | None] = {}

    def _pick_first_non_demo(tool_name: str, explicit: str | None) -> dict | None:
        if explicit:
            return resolve_db_identifier(explicit, tool_name, server=server_url, paths=paths)  # type: ignore[arg-type]
        rows = list_cached_databases(tool_name, server=server_url, paths=paths)  # type: ignore[arg-type]
        non_demo = [r for r in rows if "demo" not in (r.get("alias") or "").lower() and "toy" not in (r.get("alias") or "").lower()]
        return non_demo[0] if non_demo else (rows[0] if rows else None)

    if any(s in steps for s in ("kraken2", "bracken", "contig_kraken2")):
        entry = _pick_first_non_demo("kraken2", kraken2_db or "pluspf")
        if entry is None:
            entry = _pick_first_non_demo("kraken2", None)
        if entry:
            db_ids["kraken2"] = str(entry["db_id"])
            disks["kraken2"] = entry.get("est_disk_gb")
            rams["kraken2"] = entry.get("est_ram_gb")
            if "bracken" in steps and entry.get("bracken_matches"):
                db_ids["bracken"] = str(entry["bracken_matches"][0]["id"])
    if any(s in steps for s in ("metaphlan", "humann")):
        entry = _pick_first_non_demo("metaphlan", metaphlan_db or "mpa-vjun23")
        if entry is None:
            entry = _pick_first_non_demo("metaphlan", None)
        if entry:
            db_ids["metaphlan"] = str(entry["db_id"])
            disks["metaphlan"] = entry.get("est_disk_gb")
            rams["metaphlan"] = entry.get("est_ram_gb")
    if "humann" in steps:
        nuc = _pick_first_non_demo("humann", humann_nuc_db or "chocophlan-full")
        prot = _pick_first_non_demo("humann_protein", humann_prot_db or "uniref90")
        if nuc:
            db_ids["humann"] = str(nuc["db_id"])
            disks["humann"] = nuc.get("est_disk_gb")
            rams["humann"] = nuc.get("est_ram_gb")
        if prot:
            db_ids["humann_protein"] = str(prot["db_id"])
    if "amrfinderplus" in steps:
        entry = _pick_first_non_demo("amrfinderplus", None)
        if entry:
            db_ids["amrfinderplus"] = str(entry["db_id"])
            disks["amrfinderplus"] = entry.get("est_disk_gb")
            rams["amrfinderplus"] = entry.get("est_ram_gb")
    if "plasmidfinder" in steps:
        entry = _pick_first_non_demo("plasmidfinder", None)
        if entry:
            db_ids["plasmidfinder"] = str(entry["db_id"])
    if "checkm2" in steps:
        entry = _pick_first_non_demo("checkm2", None)
        db_ids["checkm2"] = str(entry["db_id"]) if entry else "1.0.2"
        disks["checkm2"] = entry.get("est_disk_gb") if entry else 8.0
        rams["checkm2"] = entry.get("est_ram_gb") if entry else 12.0
    return db_ids, disks, rams


def _run_galaxy_dag(
    *,
    command_name: str,
    steps: tuple[str, ...],
    r1: Path | None = None,
    r2: Path | None = None,
    reads: Path | None = None,
    sra: str | None = None,
    gx_id: str | None = None,
    contigs: Path | None = None,
    contigs_gx_id: str | None = None,
    out_dir: Path | None = None,
    kraken2_db: str | None = None,
    metaphlan_db: str | None = None,
    humann_nuc_db: str | None = None,
    humann_prot_db: str | None = None,
    abricate_db: str = "ncbi",
    download_contigs: bool = False,
    export_rocrate: bool = False,
    resume_run_id: str | None = None,
    params: dict | None = None,
    server: str | None = None,
    auto_failover: bool = True,
    confirm_non_sensitive: bool = False,
    ignore_quota_warn: bool = False,
    dry_run: bool = False,
    no_interactive: bool = False,
) -> None:
    """Shared staging, dispatch, checkpoint/resume, manifest, and RO-Crate runner for pipeline tools."""
    import requests
    from bioblend import ConnectionError as BioBlendConnectionError
    from rich.console import Console
    from rich.table import Table

    from gx import state
    from gx.auth import (
        AuthError,
        FAILOVER_SERVERS,
        get_auth_status,
        load_api_key,
        load_config,
        make_client,
        normalize_server_url,
        probe_server_health,
        retry_galaxy_call,
    )
    from gx.cache import ensure_cache_fresh, get_tool_id, sync_cache
    from gx.galaxy_runner import (
        GalaxyRunError,
        check_quota_before_run,
        create_run_history,
        get_or_create_inputs_history,
    )
    from gx.paths import get_paths
    from gx.picker import is_interactive_tty
    from gx.pipeline import STEP_TOOL_MAP, build_rocrate_zip, execute_galaxy_pipeline, plan_pipeline_steps
    from gx.probe import probe_system
    from gx.staging import (
        StagingError,
        ensure_gzip_staged,
        fetch_accession_via_fasterq,
        fetch_ena_urls_to_galaxy,
        resolve_ena_fastq_urls,
        upload_local_fastq_with_dedup,
        validate_paired_fastqs,
    )

    console = Console()
    err_console = Console(stderr=True)
    paths = get_paths()
    paths.ensure_dirs()
    is_tty = is_interactive_tty(no_interactive=no_interactive)

    resume_run = None
    resume_state: dict | None = None
    if resume_run_id:
        resume_run = state.get_run(paths.state_db, resume_run_id)
        if not resume_run or not resume_run.get("history_id"):
            err_console.print(f"[red]Error:[/red] Cannot resume {resume_run_id!r}: run or Galaxy history not found.")
            raise typer.Exit(code=1)
        meta = json.loads(resume_run.get("dispatch_json") or "{}")
        resume_state = meta.get("pipeline_state") or {}
        steps = tuple(resume_state.get("steps") or steps)
        server = resume_run.get("server_url") or server
        sample_label = str(resume_state.get("sample_label") or resume_run_id)
        out_dir = out_dir or Path(meta.get("output_dir") or f"gx_{sample_label}")
        input_mode = "galaxy_id"
        local_files: list[Path] = []
        detected_seq_format = "fastq"
    else:
        sra = sra.strip() if sra else None
        gx_id = gx_id.strip() if gx_id else None
        contigs_gx_id = contigs_gx_id.strip() if contigs_gx_id else None
        need_reads = any(s in steps for s in ("fastp", "kraken2", "metaphlan", "humann", "megahit", "bowtie2"))
        need_contigs_only = not need_reads

        if need_contigs_only:
            if sum([bool(contigs), bool(contigs_gx_id)]) != 1:
                err_console.print(f"[red]Error:[/red] {command_name} requires exactly one of --contigs or --gx-id.")
                raise typer.Exit(code=2)
            input_mode = "local" if contigs else "galaxy_id"
            local_files = [contigs] if contigs else []
            sample_label = (contigs.stem if contigs else str(contigs_gx_id))
            detected_seq_format = "fasta"
            if contigs:
                try:
                    pf_c, _ = validate_paired_fastqs(contigs, None)
                    detected_seq_format = pf_c.seq_format
                    console.print(f"[green]Pre-flight OK[/green]: {pf_c.read_count_sampled} {pf_c.seq_format.upper()} contigs sampled ({pf_c.compression})")
                except StagingError as exc:
                    err_console.print(f"[red]Pre-flight failed:[/red] {exc}")
                    raise typer.Exit(code=1)
        else:
            input_groups = sum([bool(r1 or r2), bool(reads), bool(sra), bool(gx_id)])
            if (r2 and not r1) or input_groups != 1:
                err_console.print(f"[red]Error:[/red] {command_name} requires one input source: --r1/--r2, --reads, --ena/--sra, or --gx-id.")
                raise typer.Exit(code=2)
            input_mode = "local" if (r1 or reads) else ("ena_sra" if sra else "galaxy_id")
            local_files = [p for p in (r1, r2, reads) if p is not None]
            if sra:
                sample_label = sra
            elif gx_id:
                sample_label = gx_id
            else:
                src_name = (r1 or reads).name  # type: ignore[union-attr]
                sample_label = re.sub(r"(?:[._-]R?[12](?:_001)?)?\.(?:fastq|fq|fasta|fa|fna)(?:\.(?:gz|bz2))?$", "", src_name, flags=re.IGNORECASE)
            detected_seq_format = "fastq"
            if input_mode == "local":
                try:
                    pf1, pf2 = validate_paired_fastqs(r1 or reads, r2)  # type: ignore[arg-type]
                    detected_seq_format = pf1.seq_format
                    console.print(
                        f"[green]Pre-flight OK[/green]: {pf1.read_count_sampled} {pf1.seq_format.upper()} records sampled "
                        f"({pf1.compression}) | {pf1.modal_read_len} bp" + (" | Paired R1/R2 matched" if pf2 else "")
                    )
                except StagingError as exc:
                    err_console.print(f"[red]Pre-flight failed:[/red] {exc}")
                    raise typer.Exit(code=1)
            if contigs and contigs.is_file():
                local_files.append(contigs)

        out_dir = out_dir or Path(f"gx_{sample_label}")

    probe = probe_system(output_dir=out_dir, input_paths=local_files or None, paths=paths)
    target_srv = normalize_server_url(server or str(load_config(paths).get("active_server", "https://usegalaxy.eu")))
    try:
        ensure_cache_fresh(server=target_srv, paths=paths)
    except (AuthError, requests.RequestException, OSError):
        pass

    resolved_dbs, db_disks, db_rams = _resolve_pipeline_dbs(
        server_url=target_srv,
        steps=steps,
        kraken2_db=kraken2_db,
        metaphlan_db=metaphlan_db,
        humann_nuc_db=humann_nuc_db,
        humann_prot_db=humann_prot_db,
        paths=paths,
    )
    prefetched_ena_info = None
    if sra and not resume_run:
        prefetched_ena_info = resolve_ena_fastq_urls(sra)
    local_bytes = (
        int((prefetched_ena_info or {}).get("total_bytes") or 0)
        if sra and not resume_run
        else sum(p.stat().st_size for p in local_files if p.exists())
    )
    plan_steps = plan_pipeline_steps(probe, steps, input_bytes=local_bytes, db_disks_gb=db_disks, db_rams_gb=db_rams)

    server_host = target_srv.split("://", 1)[-1].split("/", 1)[0]
    table = Table(title=f"{command_name} Plan ({sample_label})")
    table.add_column("Step", style="bold")
    table.add_column("Where", justify="center")
    table.add_column("Safe RAM", justify="right")
    table.add_column("Usable RAM", justify="right")
    table.add_column("Reason")
    for s in plan_steps:
        table.add_row(s.step, f"[cyan]CLOUD ({server_host})[/cyan]", f"{s.safe_ram_gb:.1f} GB", f"{s.usable_ram_gb:.1f} GB", "; ".join(s.reasons))
    console.print(table)

    if dry_run:
        return

    # Health + tool-parity failover across public usegalaxy.* servers when server isn't pinned
    req_tool_keys = sorted({STEP_TOOL_MAP[s] for s in steps})
    if auto_failover and server is None and not resume_run:
        ok, info = probe_server_health(target_srv)
        has_all_tools = all(get_tool_id(k, server=target_srv, paths=paths) for k in req_tool_keys)
        if not ok or not has_all_tools:
            for cand in FAILOVER_SERVERS:
                if cand == target_srv:
                    continue
                c_ok, _ = probe_server_health(cand)
                c_key, _ = load_api_key(cand, paths=paths)
                if not c_ok or not c_key:
                    continue
                if all(get_tool_id(k, server=cand, paths=paths) for k in req_tool_keys):
                    err_console.print(f"[yellow]Failover Notice:[/yellow] Switching from {target_srv} ({info or 'missing tool'}) to {cand}.")
                    target_srv = cand
                    resolved_dbs, _, _ = _resolve_pipeline_dbs(
                        server_url=target_srv,
                        steps=steps,
                        kraken2_db=kraken2_db,
                        metaphlan_db=metaphlan_db,
                        humann_nuc_db=humann_nuc_db,
                        humann_prot_db=humann_prot_db,
                        paths=paths,
                    )
                    break

    _maybe_confirm_non_sensitive(target_srv, input_mode, confirm_non_sensitive, is_tty, err_console)

    try:
        auth_st = get_auth_status(server=target_srv, paths=paths)
    except AuthError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1)
    if not auth_st.api_key:
        if is_tty:
            _perform_auth_login(server=auth_st.server_url, sync=False, prompt_sync=False)
            auth_st = get_auth_status(server=auth_st.server_url, paths=paths)
        else:
            err_console.print(f"[red]Not authenticated.[/red] Set GX_API_KEY or run: gx auth login --server {auth_st.server_url}")
            raise typer.Exit(code=1)

    resolved_tools: dict[str, str] = {}
    missing_tools: list[str] = []
    for tkey in req_tool_keys:
        tid = get_tool_id(tkey, server=auth_st.server_url, paths=paths)
        if tid:
            resolved_tools[tkey] = tid
        else:
            missing_tools.append(tkey)
    if missing_tools:
        try:
            with err_console.status(f"Syncing tool catalog from {auth_st.server_url}..."):
                sync_cache(server=auth_st.server_url, with_histories=False, paths=paths)
        except (AuthError, BioBlendConnectionError, requests.RequestException) as exc:
            err_console.print(f"[red]Failed to sync tool catalog:[/red] {exc}")
            raise typer.Exit(code=1)
        for tkey in list(missing_tools):
            tid = get_tool_id(tkey, server=auth_st.server_url, paths=paths)
            if tid:
                resolved_tools[tkey] = tid
                missing_tools.remove(tkey)
        resolved_dbs, _, _ = _resolve_pipeline_dbs(
            server_url=auth_st.server_url,
            steps=steps,
            kraken2_db=kraken2_db,
            metaphlan_db=metaphlan_db,
            humann_nuc_db=humann_nuc_db,
            humann_prot_db=humann_prot_db,
            paths=paths,
        )
    if missing_tools:
        err_console.print(f"[red]Error:[/red] Missing tool(s) on {auth_st.server_url}: {', '.join(missing_tools)}.")
        raise typer.Exit(code=1)

    run_id = resume_run_id or uuid.uuid4().hex[:8]
    probe_snapshot = {
        "total_ram_gb": probe.total_ram_gb,
        "usable_ram_gb": probe.usable_ram_gb,
        "cpu_cores": probe.cpu_cores,
        "memory_pressure_avg10": probe.memory_pressure_avg10,
        "swap_used_gb": probe.swap_used_gb,
        "uplink_mbps": probe.uplink_mbps,
    }

    with make_client(auth_st.server_url, auth_st.api_key) as gi:
        try:
            if resume_run:
                run_hid = str(resume_run["history_id"])
                reads_ref_id = str((resume_state or {}).get("refs", {}).get("reads_ref_id") or "")
                reads_is_pc = bool((resume_state or {}).get("refs", {}).get("reads_is_paired_col"))
                r2_id = (resume_state or {}).get("refs", {}).get("reads_r2_id")
            else:
                with err_console.status("Checking quota & creating Galaxy pipeline history..."):
                    check_quota_before_run(gi, ignore_warn=ignore_quota_warn)
                    inputs_hid = get_or_create_inputs_history(gi)
                    run_hid = create_run_history(gi, run_id, command_name.replace(" ", "-"))
                reads_ref_id = ""
                reads_is_pc = False
                r2_id = None
                init_refs: dict = {}

                if contigs and contigs.is_file():
                    gz_c, created_c = ensure_gzip_staged(contigs, paths=paths, seq_format="fasta")
                    try:
                        c_hda, _ = upload_local_fastq_with_dedup(
                            gi,
                            server_url=auth_st.server_url,
                            inputs_history_id=inputs_hid,
                            local_path=gz_c,
                            display_name=gz_c.name,
                            paths=paths,
                            file_type="fasta.gz",
                        )
                        copied_c = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, c_hda, source="hda"))
                        init_refs["contigs_hda_id"] = str(copied_c["id"])
                    finally:
                        if created_c:
                            gz_c.unlink(missing_ok=True)
                elif contigs_gx_id:
                    copied_c = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, contigs_gx_id, source="hda"))
                    init_refs["contigs_hda_id"] = str(copied_c["id"])

                need_reads = any(s in steps for s in ("fastp", "kraken2", "metaphlan", "humann", "megahit", "bowtie2"))
                if need_reads:
                    if sra:
                        ena_info = prefetched_ena_info if prefetched_ena_info is not None else resolve_ena_fastq_urls(sra)
                        fetched = False
                        if ena_info:
                            try:
                                hda_ids, is_paired = fetch_ena_urls_to_galaxy(gi, run_hid, ena_info)
                                reads_ref_id = hda_ids[0]
                                r2_id = hda_ids[1] if is_paired else None
                                fetched = True
                            except StagingError as exc:
                                err_console.print(f"[yellow]ENA URL fetch failed ({exc}); falling back to fasterq_dump...[/yellow]")
                        if not fetched:
                            fq_tid = get_tool_id("fasterq_dump", server=auth_st.server_url, paths=paths)
                            if not fq_tid:
                                raise GalaxyRunError("ENA URLs unavailable and fasterq_dump missing.")
                            reads_ref_id, reads_is_pc = fetch_accession_via_fasterq(gi, run_hid, sra, fq_tid)
                    elif gx_id:
                        try:
                            col = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(gx_id))
                            reads_ref_id = str(col["id"])
                            reads_is_pc = col.get("collection_type") == "paired"
                        except BioBlendConnectionError:
                            copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, gx_id, source="hda"))
                            reads_ref_id = str(copied["id"])
                    else:
                        read_inputs = [p for p in (r1, r2, reads) if p is not None]
                        staged_tmp: list[Path] = []
                        try:
                            up_ids: list[str] = []
                            for fp in read_inputs:
                                gz_p, created = ensure_gzip_staged(fp, paths=paths, seq_format=detected_seq_format)
                                if created:
                                    staged_tmp.append(gz_p)
                                hid_up, cached = upload_local_fastq_with_dedup(
                                    gi,
                                    server_url=auth_st.server_url,
                                    inputs_history_id=inputs_hid,
                                    local_path=gz_p,
                                    display_name=gz_p.name,
                                    paths=paths,
                                    file_type="fasta.gz" if detected_seq_format == "fasta" else "fastqsanger.gz",
                                )
                                if cached:
                                    console.print(f"[green]SHA-256 deduplication hit[/green] for {fp.name}.")
                                copied = retry_galaxy_call(lambda: gi.histories.copy_dataset(run_hid, hid_up, source="hda"))
                                up_ids.append(str(copied["id"]))
                            reads_ref_id = up_ids[0]
                            r2_id = up_ids[1] if len(up_ids) == 2 else None
                        finally:
                            for tmp_p in staged_tmp:
                                tmp_p.unlink(missing_ok=True)
                resume_state = {"refs": init_refs} if init_refs else None

            console.print(f"Pipeline Run [bold]{run_id}[/bold] | History: {run_hid} | Output: {out_dir}")
            console.print(f"[dim]Watch live in browser: {auth_st.server_url}/histories/view?id={run_hid}[/dim]")
            manifest = execute_galaxy_pipeline(
                gi,
                run_id=run_id,
                server_url=auth_st.server_url,
                history_id=run_hid,
                sample_label=sample_label,
                steps=steps,
                reads_ref_id=reads_ref_id,
                is_paired_collection=reads_is_pc,
                r2_hda_id=r2_id,
                resolved_tools=resolved_tools,
                resolved_dbs=resolved_dbs,
                out_dir=out_dir,
                paths=paths,
                params=params or {},
                probe_snapshot=probe_snapshot,
                resume_state=resume_state,
                download_contigs=download_contigs,
                abricate_db=abricate_db,
            )
            console.print(f"[green]Pipeline complete:[/green] {out_dir}/manifest.json ({len(manifest['completed_steps'])} steps)")
            for sname, summary in (manifest.get("summaries") or {}).items():
                console.print(f"  [bold]{sname}[/bold]: {summary}")
            for warn in manifest.get("warnings") or []:
                console.print(f"  [yellow]Warning:[/yellow] {warn}")
            if export_rocrate:
                crate_path = out_dir / f"{sample_label}.rocrate.zip"
                build_rocrate_zip(run_id, crate_path, paths=paths, gi=gi, include_galaxy_crate=False)
                console.print(f"[green]RO-Crate exported:[/green] {crate_path}")
        except KeyboardInterrupt:
            err_console.print(f"\n[yellow]Detached.[/yellow] Resume later with: [bold]gx pipeline --resume {run_id}[/bold]")
            raise typer.Exit(code=130)
        except (GalaxyRunError, StagingError, BioBlendConnectionError, requests.RequestException, ValueError) as exc:
            err_console.print(f"[red]Pipeline failed:[/red] {exc}\nResume after fixing with: gx pipeline --resume {run_id}")
            raise typer.Exit(code=1)


@app.command(rich_help_panel="Metagenomics Pipeline")
def fastp(
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", help="Forward FASTQ(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", help="Reverse FASTQ(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", help="Single-end FASTQ(.gz/.bz2) reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", help="ENA/SRA accession (0 MB upload)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy HDA or paired collection ID."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local reads contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Trim adapters and run FASTQ quality filtering via Galaxy fastp."""
    _run_galaxy_dag(command_name="gx fastp", steps=("fastp",), r1=r1, r2=r2, reads=reads, sra=sra, gx_id=gx_id, out_dir=out_dir, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def humann(
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", help="Forward FASTQ(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", help="Reverse FASTQ(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", help="Single-end FASTQ(.gz/.bz2) reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", help="ENA/SRA accession (0 MB upload)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy dataset HDA ID."),
    metaphlan_db: Optional[str] = typer.Option(None, "--metaphlan-db", help="MetaPhlAn DB alias or ID."),
    nucleotide_db: Optional[str] = typer.Option(None, "--nucleotide-db", help="HUMAnN ChocoPhlAn DB alias or ID."),
    protein_db: Optional[str] = typer.Option(None, "--protein-db", help="HUMAnN UniRef DIAMOND DB alias or ID."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local reads contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Profile microbial gene families and metabolic pathways via HUMAnN 3."""
    _run_galaxy_dag(command_name="gx humann", steps=("humann",), r1=r1, r2=r2, reads=reads, sra=sra, gx_id=gx_id, out_dir=out_dir, metaphlan_db=metaphlan_db, humann_nuc_db=nucleotide_db, humann_prot_db=protein_db, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def megahit(
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", help="Forward FASTQ(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", help="Reverse FASTQ(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", help="Single-end FASTQ(.gz/.bz2) reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", help="ENA/SRA accession (0 MB upload)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy HDA or paired collection ID."),
    download_contigs: bool = typer.Option(True, "--download-contigs/--no-download-contigs", help="Download assembled contigs FASTA locally."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local reads contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Assemble complex metagenomes with MEGAHIT (plus MetaQUAST stats)."""
    _run_galaxy_dag(command_name="gx megahit", steps=("megahit", "quast"), r1=r1, r2=r2, reads=reads, sra=sra, gx_id=gx_id, download_contigs=download_contigs, out_dir=out_dir, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def quast(
    contigs: Optional[Path] = typer.Option(None, "--contigs", "-c", help="Assembled contigs FASTA(.gz/.bz2)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy contigs HDA ID."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local contigs contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Evaluate metagenome assembly quality using MetaQUAST."""
    _run_galaxy_dag(command_name="gx quast", steps=("quast",), contigs=contigs, contigs_gx_id=gx_id, out_dir=out_dir, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def amr(
    contigs: Optional[Path] = typer.Option(None, "--contigs", "-c", help="Assembled contigs FASTA(.gz/.bz2)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy contigs HDA ID."),
    abricate_db: str = typer.Option("ncbi", "--abricate-db", help="ABRicate DB: ncbi, card, resfinder, vfdb, megares, etc."),
    host_db: str = typer.Option("pluspf", "--host-db", help="Kraken2 DB for contig host tagging."),
    with_plasmids: bool = typer.Option(True, "--plasmids/--no-plasmids", help="Run PlasmidFinder replicon typing."),
    with_host_tag: bool = typer.Option(True, "--host-tag/--no-host-tag", help="Tag AMR contigs with Kraken2 taxonomy."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local contigs contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Screen assembled contigs for AMR genes, plasmids, and host taxonomy."""
    steps = ["amrfinderplus", "abricate"]
    if with_plasmids:
        steps.append("plasmidfinder")
    if with_host_tag:
        steps.append("contig_kraken2")
    _run_galaxy_dag(command_name="gx amr", steps=tuple(steps), contigs=contigs, contigs_gx_id=gx_id, abricate_db=abricate_db, kraken2_db=host_db, out_dir=out_dir, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def mag(
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", help="Forward FASTQ(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", help="Reverse FASTQ(.gz/.bz2) reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", help="ENA/SRA accession (0 MB upload)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy paired collection ID."),
    contigs: Optional[Path] = typer.Option(None, "--contigs", "-c", help="Optional pre-assembled contigs FASTA (skips MEGAHIT)."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local reads contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show plan without running."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Recover and QC metagenome-assembled genomes (bowtie2 -> depth -> MetaBAT2 -> CheckM2)."""
    steps = ("bowtie2", "jgi_depths", "metabat2", "checkm2") if contigs else ("megahit", "quast", "bowtie2", "jgi_depths", "metabat2", "checkm2")
    _run_galaxy_dag(command_name="gx mag", steps=steps, r1=r1, r2=r2, sra=sra, gx_id=gx_id, contigs=contigs, out_dir=out_dir, server=server, confirm_non_sensitive=confirm_non_sensitive, dry_run=dry_run, no_interactive=no_interactive)


@app.command(rich_help_panel="Metagenomics Pipeline")
def pipeline(
    preset: str = typer.Option("full", "--preset", "-p", help="Preset DAG: qc, profile, functional, amr, mag, or full."),
    steps: Optional[str] = typer.Option(None, "--steps", help="Comma-separated step override (overrides --preset)."),
    config: Optional[Path] = typer.Option(None, "--config", help="Optional declarative TOML pipeline config."),
    with_humann: bool = typer.Option(False, "--with-humann", help="Include HUMAnN 3 functional profiling in the preset."),
    r1: Optional[Path] = typer.Option(None, "--r1", "-1", help="Forward FASTQ(.gz/.bz2) reads."),
    r2: Optional[Path] = typer.Option(None, "--r2", "-2", help="Reverse FASTQ(.gz/.bz2) reads."),
    reads: Optional[Path] = typer.Option(None, "--reads", "-r", help="Single-end FASTQ(.gz/.bz2) reads."),
    sra: Optional[str] = typer.Option(None, "--sra", "--ena", help="ENA/SRA accession (0 MB upload)."),
    gx_id: Optional[str] = typer.Option(None, "--gx-id", help="Galaxy HDA or paired collection ID."),
    kraken2_db: Optional[str] = typer.Option(None, "--kraken2-db", help="Kraken2 DB alias or ID."),
    metaphlan_db: Optional[str] = typer.Option(None, "--metaphlan-db", help="MetaPhlAn DB alias or ID."),
    abricate_db: str = typer.Option("ncbi", "--abricate-db", help="ABRicate DB: ncbi, card, resfinder, etc."),
    download_contigs: bool = typer.Option(False, "--download-contigs", help="Also download MEGAHIT contigs FASTA locally."),
    export_rocrate: bool = typer.Option(False, "--export-rocrate", help="Build RO-Crate 1.1 provenance zip on completion."),
    resume: Optional[str] = typer.Option(None, "--resume", help="Resume a checkpointed pipeline run ID from state.db."),
    out_dir: Optional[Path] = typer.Option(None, "--out-dir", "-o", help="Output directory for reports, manifest.json, and SHA256SUMS."),
    server: Optional[str] = typer.Option(None, "--server", "-s", help="Galaxy server preset or URL."),
    confirm_non_sensitive: bool = typer.Option(False, "--confirm-non-sensitive", help="Confirm local reads contain no protected PII."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Show full DAG dispatch plan without executing."),
    no_interactive: bool = typer.Option(False, "--no-interactive", help="Disable prompts."),
) -> None:
    """Run an end-to-end, checkpointed, reproducible metagenomics pipeline."""
    from rich.console import Console
    from gx.pipeline import load_pipeline_config, resolve_pipeline_steps

    cfg: dict = {}
    if config is not None:
        try:
            cfg = load_pipeline_config(config)
        except ValueError as exc:
            Console(stderr=True).print(f"[red]Error:[/red] {exc}")
            raise typer.Exit(code=2)
        preset = str(cfg.get("preset", preset))
        if steps is None and isinstance(cfg.get("steps"), list):
            steps = ",".join(str(x) for x in cfg["steps"])
        with_humann = bool(cfg.get("with_humann", with_humann))
        sra = sra or cfg.get("sra") or cfg.get("ena")
        kraken2_db = kraken2_db or cfg.get("kraken2_db")
        metaphlan_db = metaphlan_db or cfg.get("metaphlan_db")
        abricate_db = str(cfg.get("abricate_db", abricate_db))
        download_contigs = bool(cfg.get("download_contigs", download_contigs))
        export_rocrate = bool(cfg.get("export_rocrate", export_rocrate))

    custom = [x for x in steps.split(",")] if steps else None
    try:
        resolved_steps = resolve_pipeline_steps(preset, with_humann=with_humann, custom_steps=custom)
    except ValueError as exc:
        Console(stderr=True).print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=2)

    plan_label = "custom" if custom else preset
    _run_galaxy_dag(
        command_name=f"gx pipeline ({plan_label})",
        steps=resolved_steps,
        r1=r1,
        r2=r2,
        reads=reads,
        sra=sra,
        gx_id=gx_id,
        out_dir=out_dir,
        kraken2_db=kraken2_db,
        metaphlan_db=metaphlan_db,
        abricate_db=abricate_db,
        download_contigs=download_contigs,
        export_rocrate=export_rocrate,
        resume_run_id=resume,
        params={"preset": preset, "with_humann": with_humann, "abricate_db": abricate_db},
        server=server,
        confirm_non_sensitive=confirm_non_sensitive,
        dry_run=dry_run,
        no_interactive=no_interactive,
    )


@app.command(rich_help_panel="Cloud Lifecycle & Auth")
def export(
    run_id: str = typer.Argument(..., help="Run ID to export from state.db."),
    output: Optional[Path] = typer.Option(None, "--output", "-o", help="Output RO-Crate zip path."),
    include_galaxy_crate: bool = typer.Option(False, "--include-galaxy-crate", help="Also fetch Galaxy history rocrate.zip via API."),
    include_artifacts: bool = typer.Option(True, "--artifacts/--no-artifacts", help="Bundle downloaded local result files."),
) -> None:
    """Export a FAIR RO-Crate 1.1 provenance archive (manifest, step logs, SHA256SUMS)."""
    from rich.console import Console
    from gx import state
    from gx.auth import AuthError, get_auth_status, make_client
    from gx.paths import get_paths
    from gx.pipeline import build_rocrate_zip

    console = Console()
    err_console = Console(stderr=True)
    paths = get_paths()
    out_zip = output or Path(f"gx_{run_id}.rocrate.zip")

    try:
        if include_galaxy_crate:
            run = state.get_run(paths.state_db, run_id)
            if not run:
                raise ValueError(f"Run {run_id!r} not found.")
            auth_st = get_auth_status(server=run["server_url"], paths=paths)
            if not auth_st.api_key:
                raise AuthError("Missing API key for --include-galaxy-crate.")
            with make_client(auth_st.server_url, auth_st.api_key) as gi:
                crate = build_rocrate_zip(run_id, out_zip, paths=paths, gi=gi, include_galaxy_crate=True, include_local_artifacts=include_artifacts)
        else:
            crate = build_rocrate_zip(run_id, out_zip, paths=paths, include_galaxy_crate=False, include_local_artifacts=include_artifacts)
    except (ValueError, AuthError, RuntimeError) as exc:
        err_console.print(f"[red]Export failed:[/red] {exc}")
        raise typer.Exit(code=1)
    console.print(f"[green]RO-Crate exported:[/green] {crate}")


@app.command(rich_help_panel="Metagenomics Analysis")
def viz(
    report: Path = typer.Argument(..., exists=True, dir_okay=False, readable=True, help="Path to Kraken2 .report file."),
    bracken: Optional[Path] = typer.Option(None, "--bracken", "-b", help="Optional Bracken .tsv file for side-by-side comparison."),
    output: Optional[Path] = typer.Option(None, "--output", "-o", help="Output HTML file path."),
    title: Optional[str] = typer.Option(None, "--title", help="Custom report heading."),
) -> None:
    """Generate a self-contained interactive HTML taxonomy dashboard offline (<100 ms)."""
    from rich.console import Console

    from gx.viz import generate_kraken2_html

    out_html = generate_kraken2_html(report, output_html=output, bracken_path=bracken, title=title)
    Console().print(f"[green]Visualization saved:[/green] {out_html}")


def main() -> None:
    """Console script entry point with multicall `gx-<tool>` argv[0] dispatch."""
    invoked = Path(sys.argv[0]).stem
    if invoked.startswith("gx-") and len(invoked) > 3:
        tool_sub = invoked[3:]
        if len(sys.argv) > 1 and sys.argv[1] in {"--version", "-V", "-v"}:
            from gx import __version__

            typer.echo(f"gx {__version__}")
            return
        multicall_cmds = {
            "kraken2": (kraken2, _SmartCommand, _KRAKEN2_EPILOG),
            "metaphlan": (metaphlan, _SmartCommand, _METAPHLAN_EPILOG),
            "fastp": (fastp, None, None),
            "humann": (humann, None, None),
            "megahit": (megahit, None, None),
            "quast": (quast, None, None),
            "amr": (amr, None, None),
            "mag": (mag, None, None),
        }
        if tool_sub in multicall_cmds and isinstance(app, typer.Typer):
            args = list(sys.argv[1:])
            if args and args[0] == tool_sub:
                args = args[1:]
            sys.argv = [sys.argv[0], *args]
            single = typer.Typer(
                add_completion=True,
                context_settings=_HELP_CONTEXT,
                no_args_is_help=False,
                rich_markup_mode="rich",
            )
            fn, cls_override, epilog = multicall_cmds[tool_sub]
            if cls_override is not None:
                single.command(cls=cls_override, epilog=epilog)(fn)
            else:
                single.command()(fn)
            single(prog_name=invoked)
            return
        if not (len(sys.argv) > 1 and sys.argv[1] == tool_sub):
            sys.argv = [sys.argv[0], tool_sub, *sys.argv[1:]]
    app()
