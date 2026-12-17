"""Native NEC-2 numerical Green's functions for WG/GF jobs."""

from .codec import SavedGreen, filename, read_green, save_green

__all__ = ["SavedGreen", "filename", "read_green", "save_green"]
