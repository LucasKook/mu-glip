"""glipcut: exact learning of DMGs under mu-separation by a cut/reachability MIP.

Same optimization problem as muglip::dmg_optim() (weighted mismatch between
the graph's mu-separation model and binary test decisions); different MIP
formulation: reachability closure rows for separated decisions, cuts for
dependent decisions, subset consistency cuts and joint cuts. See solver.py.
"""

from .oracle import mu_connected, state_arcs, reachable, connection_bank, csets
from .localmodels import LOCAL_QUERIES, local_models
from .maximal import maximal_dmg
from .solver import solve, DEFAULTS

__all__ = [
    "mu_connected", "state_arcs", "reachable", "connection_bank", "csets",
    "LOCAL_QUERIES", "local_models", "maximal_dmg", "solve", "DEFAULTS",
]
__version__ = "0.1.0"
