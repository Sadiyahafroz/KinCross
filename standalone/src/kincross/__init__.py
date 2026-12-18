"""KinCROSS standalone: run the released KinCROSS kinase-site compatibility model on your own machine."""
__version__ = "1.0.0"
RELEASE_ID = "catalytic-domain-m12-v2-20261111-rc2"
from .errors import KinCROSSError          # noqa: E402,F401


def __getattr__(name):                      # keep `import kincross` light: torch is imported only when the predictor is used
    if name in ("KinCROSS", "Request"):
        from . import predictor
        return getattr(predictor, name)
    raise AttributeError(name)
