# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The `config` subcommand group — persistent configuration management."""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING

import click
from rich.table import Table

from allelix.cli import main
from allelix.cli._helpers import console
from allelix.cli._options import _DATA_DIR_OPT
from allelix.databases import resolve_data_dir
from allelix.utils.markup import literal

if TYPE_CHECKING:
    from pathlib import Path


_UNKNOWN_KEY = (
    "Unknown key {key!r}. Use 'sources.<name>', 'license.commercial', "
    "'license.<source>', 'options.cadd_full', or 'plausibility.<key>'."
)


_SOURCE_KEY_ALIASES: dict[str, str] = {"clinpgx": "pharmgkb"}


def _source_key(key: str, prefix: str) -> str:
    """The known source name in a ``sources.<name>`` or ``license.<name>`` key, or an error."""
    from allelix.config import KNOWN_SOURCES

    raw_name = key[len(prefix) :]
    name = _SOURCE_KEY_ALIASES.get(raw_name, raw_name)
    if name not in KNOWN_SOURCES:
        known = ", ".join(sorted(KNOWN_SOURCES))
        raise click.ClickException(
            f"Unknown source {raw_name!r} in {key!r}. Known sources: {known}"
        )
    return name


def _plausibility_key(key: str) -> str:
    """The threshold name in a ``plausibility.<name>`` key, or a usage error."""
    from allelix.config import PLAUSIBILITY_KEYS

    name = key[len("plausibility.") :]
    if name not in PLAUSIBILITY_KEYS:
        raise click.ClickException(
            f"Unknown plausibility key {name!r}. Known keys: {', '.join(PLAUSIBILITY_KEYS)}"
        )
    return name


@main.group()
def config() -> None:
    """Manage persistent configuration (sources, license, options, plausibility)."""


@config.command("show")
@_DATA_DIR_OPT
def config_show(data_dir: Path | None) -> None:
    """Display current configuration."""
    from allelix.annotators import _ANNOTATOR_CLASSES
    from allelix.annotators.base import Permission
    from allelix.config import load_config

    resolved = resolve_data_dir(data_dir)
    cfg = load_config(resolved)

    table = Table(title=f"Configuration ({literal(str(resolved / 'config.toml'))})")
    table.add_column("Source", style="cyan", no_wrap=True)
    table.add_column("Enabled", justify="center")
    table.add_column("Note", style="dim")
    for name, enabled in sorted(cfg.sources.items()):
        perm = cfg.permission_for(name, _ANNOTATOR_CLASSES)
        note = ""
        if perm is Permission.BLOCK_PURCHASABLE:
            # cls is guaranteed non-None — permission_for only returns
            # BLOCK_PURCHASABLE when an annotator class was resolved.
            cls = _ANNOTATOR_CLASSES[name]
            marker = "[red]no[/red]"
            note = f"requires commercial license — purchase: {cls.license.purchase_url}"
        elif perm is Permission.BLOCK_FINAL:
            marker = "[red]no[/red]"
            note = "no commercial license is available"
        elif enabled:
            marker = "[green]yes[/green]"
        else:
            marker = "[red]no[/red]"
        table.add_row(literal(name), marker, note)
    console.print(table)
    mode = "[yellow]commercial[/yellow]" if cfg.commercial else "[green]personal[/green]"
    console.print(f"License mode: {mode}")
    console.print(
        "Plausibility flag: homozygous below "
        f"{cfg.plausibility.homozygous_max_af!r}, heterozygous at or below "
        f"{cfg.plausibility.heterozygous_max_af!r} (gnomAD allele frequency)"
    )


@config.command("get")
@_DATA_DIR_OPT
@click.argument("key", required=False, default=None)
def config_get(data_dir: Path | None, key: str | None) -> None:
    """Get a configuration value (or dump entire config).

    \b
    Keys:
      sources.<name>       Show if a source is enabled
      license.commercial   Show commercial mode
      license.<source>     Show if a license is asserted for <source>
      options.cadd_full    Show full CADD tabix mode
      plausibility.<key>   Show a plausibility cut-off (homozygous_max_af,
                           heterozygous_max_af)

    \b
    Examples:
      allelix config get                     # dump entire config
      allelix config get sources.cadd        # false
      allelix config get license.cadd        # false
      allelix config get options.cadd_full   # false
    """  # noqa: D301 - plain string: click's \b marker is the backspace character
    from allelix.config import _serialize, load_config

    resolved = resolve_data_dir(data_dir)
    cfg = load_config(resolved)

    if key is None:
        console.print(f"[dim]Config: {literal(str(resolved / 'config.toml'))}[/dim]")
        click.echo(_serialize(cfg))
        return

    if key.startswith("sources."):
        click.echo(str(cfg.sources[_source_key(key, "sources.")]).lower())
    elif key == "license.commercial":
        click.echo(str(cfg.commercial).lower())
    elif key.startswith("license."):
        click.echo(str(cfg.license_held(_source_key(key, "license."))).lower())
    elif key == "options.cadd_full":
        click.echo(str(cfg.cadd_full).lower())
    elif key.startswith("plausibility."):
        click.echo(repr(getattr(cfg.plausibility, _plausibility_key(key))))
    else:
        raise click.ClickException(_UNKNOWN_KEY.format(key=key))


@config.command("set")
@_DATA_DIR_OPT
@click.argument("key")
@click.argument("value")
def config_set(data_dir: Path | None, key: str, value: str) -> None:
    """Set a configuration value.

    \b
    Keys:
      sources.<name>       Enable/disable a source (true/false)
      license.commercial   Set commercial mode (true/false)
      license.<source>     Assert you hold a commercial license for <source>
      options.cadd_full    Use full CADD tabix file instead of cache (true/false)
      plausibility.<key>   Plausibility cut-off, an allele frequency in [0, 1]:
                           homozygous_max_af (default 0.0001) or
                           heterozygous_max_af (default 0.0)

    \b
    Examples:
      allelix config set sources.snpedia false
      allelix config set license.commercial true
      allelix config set license.cadd true
      allelix config set options.cadd_full true
      allelix config set plausibility.homozygous_max_af 0.00005
    """  # noqa: D301 - plain string: click's \b marker is the backspace character
    from allelix.config import load_config, parse_frequency, save_config

    resolved = resolve_data_dir(data_dir)
    cfg = load_config(resolved)

    if key.startswith("plausibility."):
        name = _plausibility_key(key)
        number = parse_frequency(value.strip())
        if number is None:
            raise click.ClickException(
                f"Value must be an allele frequency between 0 and 1, got {value!r}"
            )
        cfg.plausibility = replace(cfg.plausibility, **{name: number})
        save_config(resolved, cfg)
        console.print(f"[dim]Config: {literal(str(resolved / 'config.toml'))}[/dim]")
        console.print(f"[green]Set {literal(key)} = {number!r}[/green]")
        return

    val_lower = value.strip().lower()
    if val_lower not in ("true", "false"):
        raise click.ClickException(f"Value must be 'true' or 'false', got {value!r}")
    bool_val = val_lower == "true"

    if key.startswith("sources."):
        cfg.sources[_source_key(key, "sources.")] = bool_val
    elif key == "license.commercial":
        cfg.commercial = bool_val
    elif key.startswith("license."):
        source_name = _source_key(key, "license.")
        if bool_val:
            from allelix.annotators import get_annotator_class

            cls = get_annotator_class(source_name)
            if cls is not None and not cls.license.licensable:
                raise click.ClickException(
                    f"{source_name} is not commercially licensable. "
                    f"This assertion has no effect and cannot be set."
                )
            cfg.license_overrides[source_name] = True
        else:
            cfg.license_overrides.pop(source_name, None)
    elif key == "options.cadd_full":
        cfg.cadd_full = bool_val
    else:
        raise click.ClickException(_UNKNOWN_KEY.format(key=key))

    save_config(resolved, cfg)
    console.print(f"[dim]Config: {literal(str(resolved / 'config.toml'))}[/dim]")
    console.print(f"[green]Set {literal(key)} = {val_lower}[/green]")
