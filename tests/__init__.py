"""Test suite for the scanmst-simulator package."""

__all__ = [
    "FakeLogger",
]


class FakeLogger:
    """Fake logger."""

    def __init__(self, name: str = "fake_logger"):
        """Initialize fake logger."""
        self.name = name

    def trace(self, *_):
        """Fake trace."""

    def debug(self, *_):
        """Fake debug."""

    def info(self, *_):
        """Fake info."""

    def warning(self, *_):
        """Fake warning."""

    def error(self, *_):
        """Fake error."""

    def critical(self, *_):
        """Fake critical."""

    def success(self, *_):
        """Fake success."""

    def complete(self, *_):
        """Fake complete."""
