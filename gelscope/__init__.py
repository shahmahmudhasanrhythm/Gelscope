"""GelScope: find lanes and bands in an agarose gel photo and estimate DNA fragment sizes."""
from .analyze import GelResult, analyze_gel
from .ladders import LADDERS

__all__ = ["analyze_gel", "GelResult", "LADDERS"]
__version__ = "0.1.0"
