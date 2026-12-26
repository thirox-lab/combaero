"""One solver configuration for every backend path (the /solve and /export
routes and NetworkRunner), so a saved drawing solved from a script gets the
same retries and limits as in the GUI."""

from __future__ import annotations

import os

from combaero.network import FlowNetwork, NetworkSolver, OtherStarts
from combaero.network._other_starts import STARTS

from .schemas import NetworkGraphSchema


def server_processes() -> int:
    """How many other starts the server runs at the same time: every one of
    them (4), as long as two processors stay free for the rest."""
    return max(1, min(len(STARTS), (os.cpu_count() or 1) - 2))


def make_solver(net: FlowNetwork, schema: NetworkGraphSchema, processes: int = 1) -> NetworkSolver:
    """``processes``: see ``OtherStarts``. A script keeps the default, since
    more need its main module guarded; the server passes ``server_processes``."""
    solver = NetworkSolver(net)
    solver.other_starts = OtherStarts(processes)
    if schema.solver_settings.incompressible_mach_limit is not None:
        solver.incompressible_mach_limit = schema.solver_settings.incompressible_mach_limit
    return solver
