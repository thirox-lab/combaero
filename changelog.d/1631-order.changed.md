- Evaluating a network whose flows run as declared is up to 40 % faster. The
  temperature propagation reads a node ahead of its turn only where the network
  has a loop; before, every outlet boundary, and the outlet of a duct with
  walls, came before the nodes they read, and almost every evaluation took a
  second pass. Roots do not change.
- `network_temperature_inputs(m_dot, flows)`: the hook an element defines to
  read other nodes' temperatures in `htc_and_T` is now called with its own flow
  and the flows it reads, so that it names only the nodes that matter there. It
  took no arguments.
