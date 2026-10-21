"""Typed errors with distinct exit codes."""

from __future__ import annotations


class ArgExtenderError(Exception):
    """Base class; `exit_code` is used by the CLI."""

    exit_code = 1


class InputError(ArgExtenderError):
    exit_code = 2


class ConfigError(ArgExtenderError):
    exit_code = 3


class ToolNotFoundError(ArgExtenderError):
    exit_code = 4


class ToolError(ArgExtenderError):
    exit_code = 5


class IntegrityError(ArgExtenderError):
    """A vendored file does not match its recorded checksum."""

    exit_code = 6
