"""interface metrics sub-package."""

# Auto-import all metric modules to trigger registration
from . import (
    contacts,  # noqa: F401
    dockq_intermediates,  # noqa: F401
    hbonds,  # noqa: F401
    lddt,  # noqa: F401
    quality,  # noqa: F401
)

__all__ = [
    "contacts",
    "quality",
    "dockq_intermediates",
    "hbonds",
    "lddt",
]
