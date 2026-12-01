"""interface metrics sub-package."""

# Auto-import all metric modules to trigger registration
from . import contacts  # noqa: F401
from . import quality  # noqa: F401
from . import dockq_intermediates  # noqa: F401
from . import hbonds  # noqa: F401
from . import lddt  # noqa: F401

__all__ = [
    "contacts",
    "quality",
    "dockq_intermediates",
    "hbonds",
    "lddt",
]
