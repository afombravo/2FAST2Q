"""
2FAST2Q: extract and count sequence features (guides, barcodes, ...) in FASTQ files.

Command line: `2fast2q -c ...` (see `2fast2q -c -h`). Python: see fast2q.api, e.g.

    import fast2q
    result = fast2q.count("fastq_folder/", guides="guides.csv")
"""
from .api import Conflict, CountResult, Extractor, GuideIndex, Match, Settings, check_library, count
from .config import version as __version__
from .errors import Fast2QError, Fast2QWarning

__all__ = [
    "count", "Settings", "CountResult",
    "GuideIndex", "Match",
    "check_library", "Conflict",
    "Extractor",
    "Fast2QError", "Fast2QWarning",
    "__version__",
]
