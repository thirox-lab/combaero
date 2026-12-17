from combaero.network import FlowNetwork, NetworkSolver
from combaero.network.components import (
    ChannelElement,
    ConvectiveSurface,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)


def verify_material_scaling() -> None:
    """Verifies that ThermalWall conductivity scales with temperature for database materials."""
    print("--- Verifying Material Conductivity Scaling ---")

    def solve_at_temp(T_hot: float) -> float:
        net = FlowNetwork()

        # Nodes
        # 0.2 bar across 10 mm ducts: Ma ~0.15, inside the incompressible
        # channels' validity. The former 10 bar drive ran them past Mach 1 and
        # put the wall ABOVE the hot gas (1055 K against 1000 K), a recovery
        # temperature no incompressible duct can produce (#588).
        net.add_node(PressureBoundary("hot_in", Pt=1.02e6, Tt=T_hot))
        net.add_node(PlenumNode("hot_p"))
        net.add_node(PressureBoundary("hot_out", Pt=1e6, Tt=T_hot))

        net.add_node(PressureBoundary("cold_in", Pt=1.02e6, Tt=300.0))
        net.add_node(PlenumNode("cold_p"))
        net.add_node(PressureBoundary("cold_out", Pt=1e6, Tt=300.0))

        # Elements (Channels with convective surfaces)
        # We use large area to ensure coupling is sensitive
        surf_area = 0.01
        net.add_element(
            ChannelElement(
                "hot_link",
                "hot_in",
                "hot_p",
                length=0.1,
                diameter=0.01,
                roughness=1e-5,
                surface=ConvectiveSurface(area=surf_area),
            )
        )
        net.add_element(
            ChannelElement(
                "hot_exit", "hot_p", "hot_out", length=0.1, diameter=0.01, roughness=1e-5
            )
        )

        net.add_element(
            ChannelElement(
                "cold_link",
                "cold_in",
                "cold_p",
                length=0.1,
                diameter=0.01,
                roughness=1e-5,
                surface=ConvectiveSurface(area=surf_area),
            )
        )
        net.add_element(
            ChannelElement(
                "cold_exit", "cold_p", "cold_out", length=0.1, diameter=0.01, roughness=1e-5
            )
        )

        # Thermal Wall with Inconel 718
        # Inconel 718 k increases with T (approx 11 W/mK at 300K, 25 W/mK at 1200K)
        wall = ThermalWall(
            id="test_wall",
            element_a="hot_link",
            element_b="cold_link",
            layers=[WallLayer(thickness=0.005, conductivity=11.0, material="inconel718")],
        )
        net.add_wall(wall)

        solver = NetworkSolver(net)
        # Solve with many steps to ensure lagged properties converge
        r = solver.solve(lambda_steps=30)

        # The layer's k at its operating temperature: the mean of its two
        # faces in the reported profile (the layer keeps its declared 11.0).
        T_faces = r["test_wall.T_interface"]
        k_final = wall.layers[0].k_at(0.5 * (T_faces[0] + T_faces[1]))
        print(f"Solved at T_hot={T_hot} K: Conductivity = {k_final:.3f} W/mK")
        return k_final

    # Solve at two points
    k_300 = solve_at_temp(300.0)
    k_1000 = solve_at_temp(1000.0)

    # Basic assertions - Inconel 718 k increases with T
    assert k_1000 > k_300, (
        f"Conductivity should increase with temperature for Inconel 718: k(300)={k_300:.3f}, k(1000)={k_1000:.3f}"
    )
    assert 10.0 <= k_300 <= 15.0, f"Expected k ~ 11.5 at 300K, got {k_300:.3f}"
    # Between 1000 K gas and 300 K coolant the layer settles near 640 K (hot
    # face ~690 K). cb.k_inconel718 gives 16.8 W/mK there (11.8 at 300 K,
    # 22.0 at 1000 K).
    assert 15.0 <= k_1000 <= 20.0, f"Expected k ~ 17 at a ~640 K layer, got {k_1000:.3f}"

    print("Success: Material conductivity scaled correctly!")


if __name__ == "__main__":
    verify_material_scaling()
