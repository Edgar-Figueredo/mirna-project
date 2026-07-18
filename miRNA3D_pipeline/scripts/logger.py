"""Centralized logging configuration for the miRNA3D pipeline.

All pipeline scripts obtain their logger through :func:`get_logger` so that
console formatting (via ``rich``) and file handlers stay consistent across
the whole codebase.
"""

from __future__ import annotations

import logging
from pathlib import Path

from rich.logging import RichHandler

_CONFIGURED_LOGGERS: set[str] = set()

DEFAULT_LOG_DIR = Path("data/logs")
LOG_FORMAT = "%(message)s"
FILE_LOG_FORMAT = "%(asctime)s | %(levelname)-8s | %(name)s | %(message)s"


def get_logger(
    name: str,
    log_dir: Path | str | None = None,
    level: int = logging.INFO,
) -> logging.Logger:
    """Return a configured logger with console (rich) and file handlers.

    Args:
        name: Logger name, typically the calling module (``__name__``) or a
            pipeline step identifier (e.g. ``"01_prepare_inputs"``).
        log_dir: Directory where the ``<name>.log`` file is written. Created
            if it does not exist. Defaults to :data:`DEFAULT_LOG_DIR`.
        level: Logging level for both handlers.

    Returns:
        A ready-to-use :class:`logging.Logger` instance. Calling this
        function multiple times with the same ``name`` returns the same
        configured logger without duplicating handlers.
    """
    logger = logging.getLogger(name)

    if name in _CONFIGURED_LOGGERS:
        return logger

    logger.setLevel(level)
    logger.propagate = False

    console_handler = RichHandler(
        show_time=True,
        show_path=False,
        markup=True,
        rich_tracebacks=True,
    )
    console_handler.setLevel(level)
    console_handler.setFormatter(logging.Formatter(LOG_FORMAT, datefmt="[%X]"))
    logger.addHandler(console_handler)

    resolved_log_dir = Path(log_dir) if log_dir is not None else DEFAULT_LOG_DIR
    resolved_log_dir.mkdir(parents=True, exist_ok=True)
    log_file = resolved_log_dir / f"{name}.log"

    file_handler = logging.FileHandler(log_file, encoding="utf-8")
    file_handler.setLevel(level)
    file_handler.setFormatter(logging.Formatter(FILE_LOG_FORMAT))
    logger.addHandler(file_handler)

    _CONFIGURED_LOGGERS.add(name)
    return logger
