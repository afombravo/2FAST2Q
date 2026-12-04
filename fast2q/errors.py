"""Errors and warnings raised by 2FAST2Q."""


class Fast2QError(Exception):
    """A problem with the input or settings that stops 2FAST2Q (e.g. an invalid guide file)."""


class Fast2QWarning(UserWarning):
    """A non-fatal problem reported while running through the Python API (e.g. duplicate guide names)."""
