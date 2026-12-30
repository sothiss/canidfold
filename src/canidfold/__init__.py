"""canidfold: Open-science structural biology gap auditor for Canidae."""

from canidfold.cli import app

__version__ = "0.1.0"


def main() -> None:
    """Entry point for the ``canidfold`` CLI."""
    app()


__all__ = ["__version__", "app", "main"]
