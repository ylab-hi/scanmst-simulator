# !/usr/bin/env python
"""Useful functions for scanmst-simulator."""
import os
import secrets
import shutil
import time
from functools import wraps
from scanmst_simulator import LoggerType
from scanmst_simulator import ToolNotFoundError
from typing import Any
from typing import Callable
from typing import List

from loguru import logger

__all__ = ["external_tool_checking", "timeit", "sleep"]


def external_tool_checking(software: List[str], log_handler: LoggerType) -> None:
    """Checking dependencies are installed."""
    for tool in software:
        output = shutil.which(tool)
        if not output:
            raise ToolNotFoundError(tool)
        log_handler.success(f"Checking for {tool} found ")


def reverse_complement(seq: str) -> str:
    """Obtain reverse complement sequence."""
    rctrans = str.maketrans("ACGT", "TGCA")
    return str.translate(seq, rctrans)[::-1]


def sleep(input_file: str, max_time: int = 30) -> None:
    """Sleep random time."""
    file_size = os.stat(input_file).st_size
    secrets.SystemRandom().seed(file_size)
    time.sleep(secrets.randbelow(max_time))


def write_series_to_file(file_name: str, series: Any) -> None:
    """Write series to file."""
    with open(file_name, "w") as f:
        for item in series:
            f.write(str(item) + "\n")


def timeit(func: Callable[..., Any]) -> Callable[..., Any]:
    """Time the function execution.

    :param func: the function to be timed
    """

    @wraps(func)
    def wrapped(*args, **kwargs):  # type: ignore
        start = time.time()
        result = func(*args, **kwargs)
        end = time.time()
        logger.debug("Function '{}' executed in {:f} s", func.__name__, end - start)
        return result

    return wrapped
