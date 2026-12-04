# !/usr/bin/env python
"""Exception for the simulator.

@Filename:    exception.py
@license:     MIT Licence
@Time:        1/24/22 9:26 AM
"""


class ScanmstExceptionError(Exception):
    """Base class for exceptions in this module."""

    pass


class NumberOfHopIsNotValidError(Exception):
    """Exception raised for errors when breakpoint not found."""

    def __init__(self) -> None:
        """Initialize the exception."""
        super().__init__("The number of hop is not valid")


class BreakpointNotFoundError(ScanmstExceptionError):
    """Exception raised for errors when breakpoint not found."""

    def __init__(self, msg: str) -> None:
        """Initialize the exception."""
        super().__init__(f"Cannot find breakpoint in current node {msg}")


class ToolNotFoundError(ScanmstExceptionError):
    """Exception raised for errors when external tool not found."""

    def __init__(self, tool: str) -> None:
        """Initialize the exception."""
        super().__init__(f"external tool: {tool} not found, please install that!")
