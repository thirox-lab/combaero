"""What a network's resolve finds on its components, and takes back.

Elements and nodes without a size of their own inherit it from their
neighbours, or derive it from another of their attributes, each in its
``resolve_topology``. ``FlowNetwork`` notes what that sets on every component
and takes it back before it resolves again: a size changed since counts, and
nothing depends on what was solved before (#1555).
"""

from __future__ import annotations

from enum import Enum
from typing import Any

import numpy as np


class _Absent(Enum):
    """An attribute that was not there. An Enum: a copied or unpickled network
    keeps the same object in its records."""

    ABSENT = 0


_ABSENT = _Absent.ABSENT


class Size:
    """A size that is the user's or found by a resolve: ``area = Size(...)``.

    Setting it notes that it was set (``_set_since``), so that one set to the
    value it had inherited counts as given too. ``FlowNetwork`` clears the note
    when the component is added and after each resolve, whose own settings are
    found, not given. ``source`` and ``auto`` name the attributes that say so
    on the component. A class whose sizes move together defines
    ``_size_set(name)``, one that cannot take one ``_size_check(name)``, which
    raises before anything is changed. Reading is a plain attribute's (no ``__get__``)."""

    def __init__(self, source: str, auto: str | None = None) -> None:
        self.source, self.auto = source, auto

    def __set_name__(self, owner: type, name: str) -> None:
        self.name = name

    def __set__(self, comp: Any, value: Any) -> None:
        check = getattr(comp, "_size_check", None)
        if check is not None:
            check(self.name)
        now = vars(comp)
        now[self.name] = value
        now.setdefault("_set_since", set()).add(self.name)
        moves = getattr(comp, "_size_set", None)
        if moves is not None:
            moves(self.name)


def _scalar(v: Any) -> bool:
    return v is None or isinstance(v, (bool, int, float, str, np.generic))


def _differ(a: Any, b: Any) -> bool:
    return repr(a) != repr(b)  # a NaN is itself


def geometry_state(comp: Any) -> dict[str, Any]:
    """What a resolve can set on a component: its scalar attributes, lists of
    them (a junction's port areas), and the area of its surface."""
    out = {
        k: (list(v) if isinstance(v, list) else v)
        for k, v in vars(comp).items()
        if _scalar(v) or (isinstance(v, list) and all(_scalar(x) for x in v))
    }
    area = getattr(getattr(comp, "surface", None), "area", None)
    if area is not None and _scalar(area):
        out["surface.area"] = area
    return out


def record_found_geometry(comp: Any, before: dict[str, Any]) -> None:
    """Note on ``comp`` what a resolve changed from ``before``, its
    ``geometry_state`` then: name -> (before, after)."""
    comp._resolved = {
        k: (before.get(k, _ABSENT), v)
        for k, v in geometry_state(comp).items()
        if _differ(before.get(k, _ABSENT), v)
    }
    comp._set_since = set()


def forget_found_geometry(comp: Any) -> None:
    """Take back what the last resolve set on ``comp``, so that the next finds
    it as in a new network (#1555).

    A size set since is the user's and stays, as if given from the start; one
    set to None is found again."""
    now = vars(comp)
    since = {
        name: size
        for name in now.get("_set_since", ())
        if isinstance(size := getattr(type(comp), name, None), Size)
    }
    for k, (before, after) in now.get("_resolved", {}).items():
        if k == "surface.area":  # it may be shared, and be back already
            if not _differ(comp.surface.area, after):
                comp.surface.area = before
        elif k in since:
            pass
        elif isinstance(before, list) and isinstance(after, list) and len(before) == len(after):
            # A junction's ports, each on its own.
            now[k] = [
                b if i >= len(now[k]) or not _differ(now[k][i], a) else now[k][i]
                for i, (b, a) in enumerate(zip(before, after, strict=True))
            ]
            if k == "port_areas":
                since_ports = [i for i, a in enumerate(after) if _differ(now[k][i], before[i])]
                for i in since_ports:
                    now["_port_area_sources"][i] = "user"
        elif now.get(k, _ABSENT) is not None and _differ(now.get(k, _ABSENT), after):
            pass  # set since, on an attribute that is no Size
        elif before is _ABSENT:
            now.pop(k, None)
        else:
            now[k] = before
    for name, size in since.items():
        given = now[name] is not None
        now[size.source] = "user" if given else ""
        if size.auto is not None:
            now[size.auto] = not given


def given_size(comp: Any, name: str) -> Any:
    """The size if it is the user's, set since the last resolve included, else
    None: what a saved network holds."""
    size, now = getattr(type(comp), name), vars(comp)
    if name in now.get("_set_since", ()) and "_resolved" in now:
        return now[name]
    return now[name] if now[size.source] == "user" else None


def given_now(comp: Any, *names: str) -> None:
    """These attributes hold what the user gives, set together with a size: a
    resolve's record of them is void."""
    record = vars(comp).get("_resolved", {})
    for name in names:
        record.pop(name, None)
