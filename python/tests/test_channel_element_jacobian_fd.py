"""Element-level Jacobian of ChannelElement against central differences.

test_channel_jacobians.py checks that the C++ correlations populate their
derivative fields. That is not the same question as whether the ELEMENT's
residual Jacobian is right, and the gap once hid a real defect: for pin-fin and
impingement surfaces the multiplier varied with mass flow but was handed to the
friction routine frozen, so d(dP)/d(mdot) was short by 10.5%.

Those surfaces were removed in 0.7.0 (issue #339). Ribbed returned under
#334 and impingement (both forms) under #337 -- both checked here the same
way as smooth, closing the gap this docstring originally flagged.
"""

import pytest

import combaero as cb
from combaero.network.components import (
    ChannelElement,
    ConvectiveSurface,
    ImpingementModel,
    NetworkMixtureState,
    RibbedModel,
    SingleJetImpingementModel,
    SmoothModel,
)

Y_AIR = cb.mole_to_mass(cb.species.dry_air())

BASE = {"m_dot": 0.35, "T_up": 600.0, "P_up": 2.0e5, "Pt_up": 2.1e5, "P_dn": 1.95e5}

SURFACES = {
    "smooth": lambda: ConvectiveSurface(area=0.1, model=SmoothModel()),
    "ribbed": lambda: ConvectiveSurface(area=0.1, model=RibbedModel(e_D=0.06, p_e=10.0)),
    "impingement": lambda: ConvectiveSurface(
        area=0.1,
        model=ImpingementModel(d_jet=0.003, xn_d=8.0, yn_d=6.0, z_d=2.0, row=3),
    ),
    "single_jet_impingement": lambda: ConvectiveSurface(
        area=0.1, model=SingleJetImpingementModel(d_jet=0.004, L_D=7.75, R_D=5.0)
    ),
}


def _channel(surface_key: str) -> ChannelElement:
    return ChannelElement(
        id="ch",
        from_node="A",
        to_node="B",
        length=0.6,
        diameter=0.025,
        roughness=1e-5,
        surface=SURFACES[surface_key](),
        # The pressure-drop form these columns and the f_multiplier check
        # read; the compressible row is a mass flow (#481), checked in
        # test_channel_compressible_flow.py.
        regime="incompressible",
    )


def _states(m_dot: float, T_up: float, P_up: float, Pt_up: float, P_dn: float):
    s_in = NetworkMixtureState(P=P_up, Pt=Pt_up, Tt=T_up, m_dot=m_dot, Y=Y_AIR)
    s_out = NetworkMixtureState(P=P_dn, Pt=P_dn, Tt=605.0, m_dot=m_dot, Y=Y_AIR)
    return s_in, s_out


def _residual(elem: ChannelElement, **kw) -> float:
    res, _ = elem.residuals(*_states(**kw))
    return res[0]


def _central_difference(elem: ChannelElement, var: str, step: float) -> float:
    plus, minus = dict(BASE), dict(BASE)
    plus[var] += step
    minus[var] -= step
    return (_residual(elem, **plus) - _residual(elem, **minus)) / (2.0 * step)


COLUMNS = [
    ("m_dot", "ch.m_dot", 1e-6),
    ("T_up", "A.Tt", 1e-3),
    ("Pt_up", "A.Pt", 1.0),
    ("P_dn", "B.Pt", 1.0),
]


@pytest.mark.parametrize("surface_key", sorted(SURFACES))
@pytest.mark.parametrize(("var", "column", "step"), COLUMNS)
def test_every_jacobian_column_matches_a_finite_difference(
    surface_key: str, var: str, column: str, step: float
) -> None:
    """Each analytic entry reproduces a central difference of the residual."""
    elem = _channel(surface_key)
    _, jac = elem.residuals(*_states(**BASE))
    analytic = jac[0].get(column, 0.0)
    numeric = _central_difference(elem, var, step)
    scale = max(abs(numeric), abs(analytic), 1e-12)
    assert abs(analytic - numeric) / scale < 1e-6, (
        f"{surface_key}/{column}: analytic {analytic:.6e} vs FD {numeric:.6e}"
    )


def test_ribbed_static_pressure_column_matches_finite_difference() -> None:
    """Issue #378: dP depends on upstream static pressure through rho(T, P)
    the same way it depends on T -- fixed alongside the T column, but not
    folded into the shared COLUMNS matrix above since only the ribbed path
    (hand-rolled in Python) has been checked to expose an 'A.P' column at
    all; the C++-backed paths are not verified here."""
    elem = _channel("ribbed")
    step = 1.0

    _, jac = elem.residuals(*_states(**BASE))
    analytic = jac[0].get("A.P", 0.0)
    numeric = _central_difference(elem, "P_up", step)

    scale = max(abs(numeric), abs(analytic), 1e-12)
    assert abs(analytic - numeric) / scale < 1e-6, (
        f"ribbed/A.P: analytic {analytic:.6e} vs FD {numeric:.6e}"
    )


def test_user_f_multiplier_scales_the_drop_and_its_derivative() -> None:
    """The user multiplier survives the 0.7.0 removal and still applies.

    It is a tuning knob, not a correlation: it encodes nothing, defaults to
    1.0, and is only ever set by a caller. Pinned here because the removal of
    the correlation-derived multipliers deleted every other test that touched
    this code path.
    """
    plain = _channel("smooth")
    scaled = _channel("smooth")
    scaled.surface.f_multiplier = 2.0

    s_in, s_out = _states(**BASE)
    dP_plain = s_in.Pt - s_out.Pt - plain.residuals(s_in, s_out)[0][0]
    dP_scaled = s_in.Pt - s_out.Pt - scaled.residuals(s_in, s_out)[0][0]

    assert dP_scaled == pytest.approx(2.0 * dP_plain, rel=1e-9)

    j_plain = plain.residuals(s_in, s_out)[1][0]["ch.m_dot"]
    j_scaled = scaled.residuals(s_in, s_out)[1][0]["ch.m_dot"]
    assert j_scaled == pytest.approx(2.0 * j_plain, rel=1e-9)


@pytest.mark.parametrize("surface_kind", ["ribbed", "pin_fin"])
@pytest.mark.parametrize("species", ["CH4", "H2O", "CO2", "H2"])
@pytest.mark.parametrize("T", [300.0, 1500.0])
@pytest.mark.parametrize("P", [1.0e5, 30.0e5])
def test_surface_drop_composition_slope_matches_fd_1619(
    surface_kind: str, species: str, T: float, P: float
) -> None:
    """#1619: ribbed and pin-fin d(dP)/dY at fixed mdot, T, P match central
    differences to < 1e-6 for CH4, H2O, CO2, and H2 in air across Re regimes
    and both flow directions."""
    import math

    import numpy as np

    from combaero.network.components import PinFinModel

    y_air = list(cb.species.dry_air_mass())
    i_sp = cb.species_index_from_name(species)
    i_n2 = cb.species_index_from_name("N2")
    Y0 = np.array([0.9 * y for y in y_air], dtype=float)
    Y0[i_sp] += 0.1
    Y0 /= Y0.sum()
    d = np.zeros_like(Y0)
    d[i_sp], d[i_n2] = 1.0, -1.0
    h = 1e-3  # smaller, the last digit of 3 MPa shows

    D = 0.02
    A = math.pi * D * D / 4.0
    mu0 = cb.viscosity(T, P, list(cb.mass_to_mole(list(Y0))))
    if surface_kind == "ribbed":
        model = RibbedModel(e_D=0.05, p_e=10.0)
        # Re_ch values across low, mid, and high flow
        mdots = [re * mu0 * A / D for re in (1500.0, 10000.0, 40000.0)]
    else:
        model = PinFinModel()
        # Pin-fin Re_D in lower (<8000), blend (8000..12500), and upper (>12500)
        a_min = A * cb.pin_fin_amin_over_afrontal(model.geometry())
        mdots = [re_d * mu0 * a_min / model.pin_diameter for re_d in (3000.0, 10000.0, 30000.0)]

    el = ChannelElement(
        "ch", "A", "B", length=0.1, diameter=D, surface=ConvectiveSurface(area=0.01, model=model)
    )
    for m_base in mdots:
        for sign in (1.0, -1.0):
            m = sign * m_base
            src_id = "A" if m >= 0.0 else "B"

            def drop(Yv: np.ndarray, m_val: float = m) -> tuple[float, dict[str, float]]:
                s_in = NetworkMixtureState(P=P, Pt=P, Tt=T, m_dot=m_val, Y=list(Yv))
                s_out = NetworkMixtureState(P=P, Pt=P, Tt=T, m_dot=m_val, Y=list(Yv))
                res, jac = el.residuals(s_in, s_out)
                return -res[0], jac[0]

            _, jac0 = drop(Y0)
            g_an = sum(-jac0.get(f"{src_id}.Y[{k}]", 0.0) * d[k] for k in range(len(Y0)))
            D1, D2 = ((drop(Y0 + s * d)[0] - drop(Y0 - s * d)[0]) / (2.0 * s) for s in (h, 2.0 * h))
            g_fd = (4.0 * D1 - D2) / 3.0
            assert abs(g_an - g_fd) < 1e-6 * abs(g_fd) + 1e-15 * P / h


@pytest.mark.parametrize("surface_kind", ["ribbed", "pin_fin"])
@pytest.mark.parametrize("heated", [False, True])
def test_merge_chamber_surface_segments_jacobian_1619(surface_kind: str, heated: bool) -> None:
    """Issue #1619 reproducer: merge chamber (300 K air + 1500 K 20% CH4 side
    stream) feeding two ribbed or pin-fin crossflow segments, adiabatic and
    with a heated wall. Scaled error of all rows must stay below 1e-6."""
    import math
    import warnings

    import numpy as np
    from _fd_jacobian import fd_jacobian, scaled_error

    from combaero.network import (
        CrossflowSegmentElement,
        FlowNetwork,
        MomentumChamberNode,
        NetworkSolver,
        OrificeElement,
        PinFinModel,
        PlenumNode,
        PressureBoundary,
        ThermalWall,
        WallLayer,
    )

    y_air = list(cb.species.dry_air_mass())
    y_mix = [0.8 * y for y in y_air]
    y_mix[cb.species_index_from_name("CH4")] += 0.2

    g = FlowNetwork()
    d = math.sqrt(4.0 * 5e-4 / math.pi)
    g.add_node(PressureBoundary("main_in", Pt=1.02e5, Tt=300.0, Y=y_air))
    g.add_node(PressureBoundary("side_in", Pt=1.05e5, Tt=1500.0, Y=y_mix))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=y_air))
    g.add_node(MomentumChamberNode("mc", main_inlet="main_ch", area=5e-4))
    g.add_node(PlenumNode("mid"))
    g.add_element(ChannelElement("main_ch", "main_in", "mc", length=0.1, diameter=d))
    g.add_element(
        OrificeElement("side_or", "side_in", "mc", diameter=0.01, Cd=0.7, correlation="fixed")
    )

    def make_surface() -> ConvectiveSurface:
        model = RibbedModel(e_D=0.05, p_e=10.0) if surface_kind == "ribbed" else PinFinModel()
        return ConvectiveSurface(area=0.01, model=model)

    seg1 = CrossflowSegmentElement(
        "seg1", "mc", "mid", length=0.05, area=5e-4, to_kappa=0.0, next_seg="seg2"
    )
    seg1.surface = make_surface()
    seg2 = CrossflowSegmentElement(
        "seg2", "mid", "out", length=0.05, area=5e-4, from_kappa=0.0, prev_seg="seg1"
    )
    seg2.surface = make_surface()
    g.add_element(seg1)
    g.add_element(seg2)

    if heated:
        g.add_node(PressureBoundary("hi", Pt=1.2e5, Tt=1800.0, Y=y_air))
        g.add_node(PressureBoundary("ho", Pt=1.0e5, Tt=1800.0, Y=y_air))
        g.add_element(
            ChannelElement(
                "hot",
                "hi",
                "ho",
                length=0.1,
                diameter=0.02,
                surface=ConvectiveSurface(area=0.01, model=SmoothModel()),
            )
        )
        g.add_wall(ThermalWall("w1", "hot", "seg1", layers=[WallLayer(0.002, 20.0)]))

    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r.get("__message__")
    x = np.array(r["__x_solution__"])
    _, J = s._residuals_and_jacobian(x)
    err = scaled_error(J, fd_jacobian(s, x), x)
    assert float(err.max()) < 1e-6, f"{surface_kind} heated={heated}: max err {err.max():.3e}"


@pytest.mark.parametrize("surface_kind", ["ribbed", "pin_fin"])
@pytest.mark.parametrize("flip", [False, True])
def test_plenum_fed_surface_channel_composition_jacobian_1619(
    surface_kind: str, flip: bool
) -> None:
    """#1619: ChannelElement leaving a mixing plenum (rest-feed static state)
    in both forward and reversed flow must have scaled_error < 1e-6."""
    import warnings

    import numpy as np
    from _fd_jacobian import fd_jacobian, scaled_error

    from combaero.network import (
        FlowNetwork,
        NetworkSolver,
        OrificeElement,
        PinFinModel,
        PlenumNode,
        PressureBoundary,
    )

    y_air = list(cb.species.dry_air_mass())
    y_mix = [0.8 * y for y in y_air]
    y_mix[cb.species_index_from_name("CH4")] += 0.2

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=y_air))
    g.add_node(PressureBoundary("b", Pt=1.06e5, Tt=1500.0, Y=y_mix))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=y_air))
    g.add_node(PlenumNode("m"))
    g.add_element(OrificeElement("oa", "a", "m", diameter=0.01, Cd=0.7, correlation="fixed"))
    g.add_element(OrificeElement("ob", "b", "m", diameter=0.008, Cd=0.7, correlation="fixed"))
    model = RibbedModel(e_D=0.05, p_e=10.0) if surface_kind == "ribbed" else PinFinModel()
    if flip:
        g.add_element(
            OrificeElement("drain", "m", "out", diameter=0.002, Cd=0.7, correlation="fixed")
        )
        ends = ("out", "m")
    else:
        ends = ("m", "out")
    g.add_element(
        ChannelElement(
            "ch",
            *ends,
            length=0.2,
            diameter=0.02,
            surface=ConvectiveSurface(area=0.02, model=model),
        )
    )

    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r.get("__message__")
    x = np.array(r["__x_solution__"])
    _, J = s._residuals_and_jacobian(x)
    err = scaled_error(J, fd_jacobian(s, x), x)
    assert float(err.max()) < 1e-6, f"{surface_kind} flip={flip}: max err {err.max():.3e}"


@pytest.mark.parametrize(
    ("p_drive", "re_band"),
    [
        (1.05e5, "lower"),
        (1.25e5, "blend"),
        (2.0e5, "upper"),
    ],
)
def test_pin_fin_network_across_re_regimes_1619(p_drive: float, re_band: str) -> None:
    """#1619: pin-fin network behind a mixing plenum across lower (<8000),
    blend (8000..12500), and upper (>12500) Re_D regimes."""
    import warnings

    import numpy as np
    from _fd_jacobian import fd_jacobian, scaled_error

    from combaero.network import (
        FlowNetwork,
        NetworkSolver,
        OrificeElement,
        PinFinModel,
        PlenumNode,
        PressureBoundary,
    )

    y_air = list(cb.species.dry_air_mass())
    y_mix = [0.8 * y for y in y_air]
    y_mix[cb.species_index_from_name("CH4")] += 0.2

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=p_drive, Tt=300.0, Y=y_air))
    g.add_node(PressureBoundary("b", Pt=p_drive + 0.05 * (p_drive - 1.0e5), Tt=1500.0, Y=y_mix))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=y_air))
    g.add_node(PlenumNode("m"))
    g.add_element(OrificeElement("oa", "a", "m", diameter=0.015, Cd=0.7, correlation="fixed"))
    g.add_element(OrificeElement("ob", "b", "m", diameter=0.012, Cd=0.7, correlation="fixed"))
    g.add_element(
        ChannelElement(
            "ch",
            "m",
            "out",
            length=0.1,
            diameter=0.02,
            surface=ConvectiveSurface(area=0.01, model=PinFinModel()),
        )
    )

    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r.get("__message__")
    re_s = r["ch.Re_surface"]
    if re_band == "lower":
        assert re_s < 8000.0, f"expected lower Re_D regime, got {re_s}"
    elif re_band == "blend":
        assert 8000.0 < re_s < 12500.0, f"expected blend Re_D regime, got {re_s}"
    else:
        assert re_s > 12500.0, f"expected upper Re_D regime, got {re_s}"
    x = np.array(r["__x_solution__"])
    _, J = s._residuals_and_jacobian(x)
    err = scaled_error(J, fd_jacobian(s, x), x)
    assert float(err.max()) < 1e-6, f"band={re_band} Re_D={re_s}: max err {err.max():.3e}"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
