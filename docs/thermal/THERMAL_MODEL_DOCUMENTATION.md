# Thermal Model Documentation

## Table of Contents
1. [Overview](#overview)
2. [Physical Theory](#physical-theory)
3. [Architecture](#architecture)
4. [Algorithms](#algorithms)
5. [Two-Leg Cores (Ring Network)](#two-leg-cores-ring-network)
6. [Material Properties](#material-properties)
7. [References](#references)

---

## Overview

The MKF thermal analysis module calculates steady-state temperature distribution in magnetic components (inductors, transformers) by modeling:

- **Heat Generation**: Core losses (hysteresis, eddy current), winding losses (DC resistance, proximity, skin effect)
- **Heat Transfer**: Conduction (through solids), convection (to air), radiation (at high temperatures)
- **Geometric Modeling**: Node-based thermal network with surface quadrant subdivision

### Key Features

- Per-turn thermal modeling for accurate hotspot detection
- Quadrant-based surface representation for directional heat transfer
- Support for toroidal, concentric (E, ETD, PQ, etc.) and two-leg (U, UI, UR, UT, C) core types
- Natural and forced convection modeling
- Insulation layer modeling (inter-turn, turn-to-core)
- Automatic thermal schematic generation

---

## Physical Theory

### Thermal-Electrical Analogy

The thermal system is modeled using the well-established thermal-electrical analogy:

| Thermal Quantity | Symbol | Unit | Electrical Equivalent |
|-----------------|--------|------|----------------------|
| Temperature | T | °C | Voltage (V) |
| Heat Flow | Q | W | Current (I) |
| Thermal Resistance | R_th | K/W | Resistance (R) |
| Thermal Capacitance | C_th | J/K | Capacitance (C) |

**Ohm's Law for Heat Transfer:**
```
ΔT = Q × R_th
```

### Conduction Resistance

For heat conduction through a solid:

```
R_cond = L / (k × A)  [K/W]
```

Where:
- **L** = Length of heat path [m]
- **k** = Thermal conductivity [W/(m·K)]
- **A** = Cross-sectional area perpendicular to heat flow [m²]

**For composite materials** (e.g., wire with insulation):
```
R_total = R_wire + R_insulation1 + R_gap + R_insulation2
        = t_wire/k_wire/A + t_ins/k_ins/A + gap/k_air/A + t_ins/k_ins/A
```

### Convection Resistance

For heat transfer to surrounding fluid (air):

```
R_conv = 1 / (h × A)  [K/W]
```

Where:
- **h** = Convection coefficient [W/(m²·K)]
- **A** = Exposed surface area [m²]

#### Natural Convection (Churchill-Chu Correlation)

For vertical plates and cylinders:

```
Nu_L = {0.825 + 0.387 Ra_L^(1/6) / [1 + (0.492/Pr)^(9/16)]^(8/9)}²

h = Nu_L × k_air / L
```

Where:
- **Nu_L** = Nusselt number (dimensionless)
- **Ra_L** = Rayleigh number = g β (T_s - T_∞) L³ / (ν α)
- **Pr** = Prandtl number ≈ 0.71 for air
- **k_air** = Thermal conductivity of air [W/(m·K)]
- **L** = Characteristic length (surface area / perimeter) [m]

**Grashof Number:**
```
Gr = g β (T_s - T_∞) L³ / ν²
```

**Rayleigh Number:**
```
Ra = Gr × Pr
```

### Radiation Resistance

At high temperatures, radiation becomes significant:

```
R_rad = 1 / (h_rad × A)  [K/W]

h_rad = ε × σ × (T_s² + T_a²) × (T_s + T_a)
```

Where:
- **ε** = Surface emissivity (0-1, typically 0.9 for oxidized copper)
- **σ** = Stefan-Boltzmann constant = 5.67×10⁻⁸ W/(m²·K⁴)
- **T_s** = Surface temperature [K]
- **T_a** = Ambient temperature [K]

---

## Architecture

### Node-Based Thermal Network

The magnetic component is discretized into thermal nodes:

```
┌─────────────────────────────────────────────────────────────┐
│                    Thermal Network                          │
├─────────────────────────────────────────────────────────────┤
│                                                             │
│   Core Nodes          Turn Nodes              Ambient      │
│   ┌─────┐            ┌───────┐                 ┌───┐       │
│   │Core0│◄──────────►│Turn0_i│◄───────────────►│   │       │
│   └──┬──┘            └───┬───┘                 │ A │       │
│      │                   │                     │ m │       │
│   ┌──▼──┐            ┌───▼───┐                 │ b │       │
│   │Core1│◄──────────►│Turn0_o│◄───────────────►│ i │       │
│   └─────┘            └───┬───┘                 │ e │       │
│                          │                     │ n │       │
│   Bobbin Nodes      ┌────▼────┐                │ t │       │
│   ┌───────┐         │Turn1_i  │◄──────────────►│   │       │
│   │Bobbin0│◄───────►└─────────┘                └───┘       │
│   └───────┘                                                 │
│                                                             │
└─────────────────────────────────────────────────────────────┘
```

### ThermalNode Structure

Each node contains:

```cpp
struct ThermalNetworkNode {
    // Identification
    std::string name;              // e.g., "Turn_0_Inner", "Core_Column_0"
    ThermalNodePartType part;      // CORE, TURN, BOBBIN, AMBIENT
    
    // Geometry
    std::vector<double> physicalCoordinates;  // [x, y, z] in meters
    Dimensions dimensions;         // width, height, depth
    
    // Thermal State
    double temperature;            // Current temperature [°C]
    double powerDissipation;       // Heat generation [W]
    
    // Surface Quadrants (4 quadrants for turns)
    std::array<ThermalNodeQuadrant, 4> quadrants;
};
```

### Quadrant System

Turn surfaces are divided into 4 quadrants for directional heat transfer modeling:

**Toroidal Cores (Polar Coordinates):**

```
                    TL (Tangential Left, +θ direction)
                              ↑
                              │
    RI (Radial Inner) ←───────●───────→ RO (Radial Outer)
    Toward center             │        Away from center
    (smaller radius)          │        (larger radius)
                              ↓
                    TR (Tangential Right, -θ direction)
```

**Concentric Cores (Cartesian Coordinates):**

```
                         T (Top, +Y)
                          ↑
                          │
    L (Left, -X) ←────────●────────→ R (Right, +X)
                          │
                          ↓
                         B (Bottom, -Y)
```

### ThermalResistanceElement Structure

Connections between node quadrants:

```cpp
struct ThermalResistanceElement {
    size_t nodeFromId;          // Source node index
    ThermalNodeFace quadrantFrom;  // Source quadrant face
    size_t nodeToId;            // Destination node index
    ThermalNodeFace quadrantTo;    // Destination quadrant face
    
    HeatTransferType type;      // CONDUCTION, CONVECTION, RADIATION
    double resistance;          // Thermal resistance [K/W]
    
    // For conduction calculations
    double length;              // Heat path length [m]
    double area;                // Contact area [m²]
    double thermalConductivity; // Material k [W/(m·K)]
};
```

---

## Algorithms

### Turn-to-Turn Connection Algorithm

This algorithm determines which turn quadrants should be connected via conduction.

```
ALGORITHM: CreateTurnToTurnConnections

INPUT:  turnNodes - list of turn node indices
        minConductionDist - threshold distance for connection
OUTPUT: thermalResistances - list of resistance elements

FOR each pair of turns (i, j) where i < j:
    
    // 1. Calculate center-to-center distance
    dx = turn[i].x - turn[j].x
    dy = turn[i].y - turn[j].y
    centerDist = sqrt(dx² + dy²)
    
    // 2. Calculate surface distance
    extent_i = min(turn[i].width, turn[i].height) / 2
    extent_j = min(turn[j].width, turn[j].height) / 2
    surfaceDist = centerDist - extent_i - extent_j
    
    // 3. Check connection criterion
    threshold = min(minDim_i, minDim_j) / 4
    IF surfaceDist > threshold:
        CONTINUE  // Too far apart
    
    // 4. Find facing quadrants (toroidal only)
    IF toroidalCore:
        angle_i = atan2(turn[i].y, turn[i].x)
        angle_j = atan2(turn[j].y, turn[j].x)
        
        // Direction from turn i to turn j
        dirX = -dx / centerDist
        dirY = -dy / centerDist
        
        // Find quadrant of turn i that best faces turn j
        bestDot = -1
        FOR each quadrant Q in turn[i]:
            qx, qy = GetQuadrantDirection(angle_i, Q.face)
            dot = qx*dirX + qy*dirY
            IF dot > bestDot:
                bestDot = dot
                face_i = Q.face
        
        // Find quadrant of turn j that best faces turn i
        bestDot = -1
        FOR each quadrant Q in turn[j]:
            qx, qy = GetQuadrantDirection(angle_j, Q.face)
            dot = qx*(-dirX) + qy*(-dirY)
            IF dot > bestDot:
                bestDot = dot
                face_j = Q.face
        
        // Create resistance between facing quadrants
        CREATE_RESISTANCE(turn[i], face_i, turn[j], face_j)
    
    ELSE:
        // Concentric: use standard quadrant based on relative position
        CREATE_RESISTANCE(turn[i], face_i, turn[j], face_j)
```

### Convection Blocking Algorithm

Determines which quadrants are exposed to air (convection) vs blocked by other turns.

```
ALGORITHM: DetermineConvectionExposure

INPUT:  node - turn node to check
        allNodes - list of all nodes
OUTPUT: exposedQuadrants - list of quadrants with convection to air

maxBlockingDist = max(wireWidth, wireHeight)
minRadialDiff = min(wireWidth, wireHeight) / 4

FOR each quadrant Q in node.quadrants:
    isExposed = TRUE
    
    IF Q.face == RADIAL_INNER:
        FOR each otherNode in allNodes:
            IF otherNode == node: CONTINUE
            
            otherR = sqrt(otherNode.x² + otherNode.y²)
            nodeR = sqrt(node.x² + node.y²)
            radialDiff = nodeR - otherR
            
            // Check if significantly closer AND within blocking range
            IF radialDiff > minRadialDiff AND radialDiff < maxBlockingDist:
                angleDiff = |atan2(node.y, node.x) - atan2(otherNode.y, otherNode.x)|
                IF angleDiff < 0.3 radians:  // ~17 degrees
                    isExposed = FALSE
                    BREAK
    
    ELSE IF Q.face == RADIAL_OUTER:
        // Similar logic for outward direction
        ...
    
    IF isExposed:
        CREATE_CONVECTION_RESISTANCE(node, Q.face, ambient)
```

### Thermal Circuit Solver

The thermal network is solved as a linear system:

```
ALGORITHM: SolveThermalCircuit

INPUT:  nodes - list of thermal nodes
        resistances - list of thermal resistances
OUTPUT: nodeTemperatures - temperature at each node

// Build conductance matrix G (inverse of resistance)
// Matrix size: N × N where N = number of nodes

FOR each node i:
    G[i][i] = sum of conductances connected to node i
    FOR each resistance R connected between i and j:
        conductance = 1 / R.resistance
        G[i][j] -= conductance
        G[i][i] += conductance

// Build power vector P
FOR each node i:
    P[i] = nodes[i].powerDissipation

// Solve system: G × T = P
// Using Gaussian elimination or sparse matrix solver
T = SOLVE_LINEAR_SYSTEM(G, P)

RETURN T
```

---

## Two-Leg Cores (Ring Network)

A core of family U, UI, UR, UT or C has two legs joined by two yokes, with one window between the legs. Such a
core gets its own network, the ring network. The core side lives in `TemperatureRing.cpp` and the coil side in a
block of `Temperature.cpp`. Every other core keeps the concentric network described above, including the
three-leg path for a coil on an outer leg (ABT #1735). Each edit to the shared code is a branch that runs only on
a ring, so a three-leg core's network and temperatures do not change.

### When It Runs

The ring network runs when the core is not a toroid, its shape family is U, UI, UR, UT or C, and either the run
is core-only or the winding is not planar.

- **Family, not column count.** EP and small EPX cores also have two columns, but the second sits behind the
  main leg. They stay on the concentric network.
- **0, 1 or 2 coils**, one per leg, equal or not. A coil on either leg is allowed.
- **A core-only run reads only the core.** Both legs are bare. The advisers solve core-only candidates with a
  placeholder coil, so the ring never reads that coil.
- **A planar winding on a two-leg core** keeps the concentric path.
- **Core checks.** The core must have exactly two processed columns, both at z = 0, with their axes at least
  half their summed widths apart, and core window 0 must have a width and a height. A ring family that fails
  these is refused as bad core data (`INVALID_CORE_DATA`).

### Nodes

The model is full depth. Both legs and both yokes sit where they are: there is no half model, nothing is
mirrored, and no area carries a factor of 2.

| Node | Name | Part | Position |
|---|---|---|---|
| each leg | `Core_Column_<columnIndex>` | `CORE_LATERAL_COLUMN` | the leg's axis, y = 0 |
| top yoke | `Core_Top_Yoke` | `CORE_TOP_YOKE` | between the legs, above the window |
| bottom yoke | `Core_Bottom_Yoke` | `CORE_BOTTOM_YOKE` | between the legs, below the window |

- Both legs are lateral parts, column 0 too. Core radiation to the room covers lateral and yoke parts only.
- On a piece-and-plate core (UI, UT) the plate is the top yoke.
- **No bobbin nodes.** A coil's former is part of the link from that coil to its leg (below).
- **Turns and tapes** use the concentric node builders: one node per turn with its full loss, and one node per
  insulation layer. Each node carries the index of the leg it is wound on, and its wrap is measured on that
  leg's own former.

### Formers

Each wound leg reads its former from its own bobbin record: with a list of bobbins (`coil.bobbin` as an array),
the element that owns the leg's bobbin window; with one bobbin, that bobbin.

- The former's outer surface is where layer 1 rests. Its `columnThickness` is the whole path from the coil to the
  leg (see "What the Model Leaves Out").
- When the record's window does not start at its column surface, measured from this leg's axis, the former is
  taken as the leg plus the record's column wall, and the run logs it.
- The plastic's thermal conductivity comes from the wound leg's own record, by the same rule
  `getBobbinThermalConductivity` uses. Both formers must name the same plastic.
- A section must lie in the bobbin window it names, on the side of its leg that faces the window. When the core
  has one window per leg and the bobbin lists as many windows as the core, each section must sit on its core
  window's column. A one-window record names its leg on its own window, so a lone record on leg 1 is still
  window 0.

A coil that breaks these rules is refused as `INVALID_COIL_CONFIGURATION`. Refused with `NotImplementedException`: a leg wound from two bobbin windows (chambers), bobbin windows of
different orientation or shape, an oblong former, and two formers of different plastics. Two coils that overlap
across the window, or a coil that does not fit its former, raise a typed `CoilException`
(`COIL_WINDING_ERROR`), which the advisers cull.

### Core Loss Split

One flux runs around the ring, so a section of area A runs at `Ae / A` times the engine's flux density. The
core loss is split by section volume, weighted by about the 2.5th power of that ratio:

```
path(leg i)  = height_i
path(yoke)   = (le - sum of leg heights) / 2
area(yoke)   = yoke thickness x core depth
w(node)      = area x path x (Ae / area)^2.5
P(node)      = coreLosses x w(node) / (sum of all w)
```

The shares sum to 1. Where every section has area Ae, each node gets the engine's loss density. If `le` is
missing or not longer than the two legs, each yoke's path is the core width, and the run logs it. Copper loss
stays per turn, as on every other core.

### Links

| Link | Resistance |
|---|---|
| leg to yoke (four links) | conduction up half the leg and half the yoke, then along the yoke to its node; plus still air across each gap near that end of the leg; plus a spacer between a leg tip and the plate on a piece-and-plate core |
| turn to turn, turn to tape | as on the concentric network, but only inside one coil: the two coils never meet turn to turn |
| coil to its own leg | per item that the leg can see (the item nearest the leg shadows the rest): the air film from the item's face to the former, plus conduction through the former's wall |
| coil to coil, across the window | per run of the window with the same two facing fronts: each face's film plus air to the gap's mid-plane, in series, over the smaller front area |
| a front with no front facing it | to the other leg, or through its former's wall when the run lies within that former |
| coil ends | to the flange's inner face and through the flange to the yoke; on a bare tube, across the air to the yoke |

A *front* is the item of a coil that reaches furthest into the window at a given height. The window is cut into
strips at every item's top and bottom edge; consecutive strips with the same fronts form a *run*, and each run
gets its links once. A front covered by another item gets no window link, since it already has a path.

The coil-to-coil link carries no heat when the two coils are equal. It is the only path between the coils.

**Window share.** Each face of a coil faces partly the window and partly the room. For a radial face at its own
radius `r_f`:

```
rectangular former:  s = min(2 x former half-depth, core depth) / wrap(r_f)
round former:        s = 0.25
```

An end face takes the share of its wrap that lies inside the yokes' footprint in plan, as upstream's rule for the
concentric network does (ABT #1816). On a rectangular former at least as deep as the core the two rules give the
same number. `wrap(r)` is the turn length at radius r on that leg's former.

**Radiation.** Under `includeRadiation`:

- Each face sends `(1 - s)` of its area to the room, as on the concentric network.
- Its window share radiates only across the window, never to its own leg behind it. Each run with a link gets a
  radiation resistor to what faces it, over the same area, with the exchange emissivity
  `1 / ((1 - e1) / e1 + 1 / F + (1 - e2) / e2)`.
- **One view factor per facing envelope.** A strip in the middle of the window sees the whole coil or leg that
  faces it, not only its own strip. So the runs between the two coils' fronts share one F, and the runs that face
  the same leg face or former share another. F is that of two aligned parallel rectangles (Incropera, Table
  13.2): as tall as the group's span, as deep as its shallowest front, at its area-weighted mean gap. A group of
  one run keeps its own rectangle.
- Each front also radiates `(1 - F)` of its run area to the room, through the window's open ends.
- Two fronts that touch (gap 0) get no radiation resistor: the view factor is undefined there, and the
  conduction link already joins them.

**Exterior.** Each yoke convects from its plate (`core width x core depth`) and its band
(`2 (core width + core depth) x yoke thickness`). A leg shows the room its outer face and both ends: the band
under its coil is covered, the band on the former past the coil convects through the former's wall, and the band
past the former convects bare. The coils' outer faces convect as on the concentric network.

### The Temperature Plot

`Painter::paint_temperature_field` draws each leg and yoke where it stands. A former has no node, so the plot
draws each wound leg's wall on both sides of the leg: from the bore to the tube's outer face, over the leg's bobbin
window, with the flanges of the record that owns that window. The outer face stands at the record's column width
when the record's window for the leg starts there. Otherwise the record does not describe this leg's former, and
the face stands at the leg's half width plus the record's wall, as the network takes it.

The wall is coloured at the midpoint of the leg's temperature and the mean temperature of the leg's first layer.
The first layer is every item the network joins to the leg through the wall: the turns and tapes of that leg's
coil that no other item of the coil hides from the leg. Tapes count. A layer drawn less than 1e-9 m thick, with
no stated thickness, is the winder's marker between touching layers; the network makes no node of it, so it hides
nothing.

Each turn and tape belongs to the leg its section is wound on, not to the leg whose axis is nearest. This holds
for the walls' first layers, for the legs whose turns show their second crossings, and for the leg about whose
axis a tape's far side is mirrored.

```
              A's axis    halfway     B's axis
                 :           :           :
            ┌──────────────────────────────┐
            │             yoke             │
            │         ┌────────────────┐   │
  Tttttttttt│         │tttttttttT      │   │      x
  Tttttttttt│    A    │tttttttttT      │ B │      x
  Tttttttttt│         │tttttttttT      │   │      x
            │         └────────────────┘   │
            │             yoke             │
            └──────────────────────────────┘

  t  a turn of the coil wound on leg A        T  that coil's outer tape
  x  where the nearest axis would put the tape's far side
```

Right of `halfway` the coil is nearer leg B's axis, yet its far sides stay on leg A's room side.

An item that names no section belongs to the leg that the bobbin's only window names, or to the main leg if that
window names none. Where the network cannot place an item, because it names no section and the bobbin has more
than one window, or because it names a section the coil does not describe, the network refuses the coil. The
plot, which can draw without the network, then takes the leg whose axis is nearest.

The plot draws no wall in these cases:

| Case | Network has a wall |
|---|---|
| The leg's record has a zero `columnThickness` | no |
| Planar winding, which the network solves on the concentric path | no |
| Core-only solve: the network reads no coil, so it builds no turn, tape or link to the leg | no |
| Full solve, but the leg's own temperature is missing from the map | yes |
| Full solve, but none of the leg's first-layer items has a temperature in the map | yes |

The wall's title, `Bobbin_Column_<k> (between leg and first layer): <T> °C`, says it is not a node. The clearance
between the bore and the leg is left as background.

### What the Model Leaves Out

- **Varnish.** The model assumes the former fits its leg closely and the part is vacuum varnished, so no air
  lies between the former and the leg. The former's wall is the whole path, and the record's clearance is not
  charged. MKF has no varnish setting, so the windings get **no varnish credit**: the spaces between turns and
  layers are taken as air. This errs hot, by an amount no one has measured.
- **The closed window.** Nothing in the window convects, and the core's window faces are not counted as
  exterior. A face in the window exchanges heat only with what stands across it, by conduction through still
  air, and by radiation to it and out through the window's open ends. Three-leg cores leave their window faces
  out too, so the advisers compare like with like. The cost, on a large UI transformer with two equal coils that
  fill the window:

  | Case | Effect of the closed window on the hottest node |
  |---|---|
  | two equal coils | reads about 3 % hot (the window share would convect like the outer skin) |
  | one coil, the other leg bare | the hottest node about 3 % hot; the bare leg about 6 % hot with its window face counted |
  | bare core (as the advisers run every two-leg shape) | the legs about 5 K hot at the same losses; 12 % of the ferrite's surface is left out |

  A window emptier than these errs more. An open window (convection in the window, and the window faces as
  exterior) needs a slot correlation and is a follow-up.
- **Flanged formers.** A flanged former has no flange node. Its end faces' room share looks at the flange but
  convects as if bare, and the flange's own overhang, which would cool, is not modelled. The two errors have
  opposite signs, and their sum is not known. A flange node per leg is a follow-up.
- **Mid-leg gaps.** Each leg is one node, so a gap in the middle half of a leg sits at the node and is left out
  (the run logs it). It matters only when the two yokes are cooled unequally, such as with a cold plate under
  one. A gap without coordinates is left out too.
- **One copper temperature.** The loss loop evaluates both coils' copper at one turn temperature. With equal
  coils this changes nothing.

### Plausible Range

The ring tests pin the code to these formulas: heat balance, equal coils at equal temperatures, and every area,
share, loss and link against a closed form. They cannot judge the formulas. On a large UI transformer with two
equal coils, each untested choice moves the hottest node's rise by:

| Choice | Effect if it were otherwise |
|---|---|
| no charge for the bore clearance | +2 % with varnish of k 0.2 W/(m K) in it; +12 % if the clearance stays air |
| the closed window | -3 % if the window share convected like the skin |
| the window's open ends for radiation | +1.4 % without them |
| one node per leg and per yoke | against a sliced reference, the legs read about 5 % high and the yokes about 10 % low |
| the film law (Churchill-Chu, vertical, core height) | +11 % at 0.85 of it, -9 % at 1.15 |
| the ferrite's conductivity | about 1 % for k from 3.5 to 5.0 W/(m K) |

So networks from about 4 % below to 11 % above the computed hottest-node rise pass every rule. Only a measured
heat run, with thermocouples on a leg at the coil end, on the outer layer at mid-height and on a yoke, can say
which is right. No two-leg part has been measured yet.

---

## Material Properties

### Ferrite Core Materials

| Material | k [W/(m·K)] | Source |
|----------|-------------|--------|
| 3C90 | 4.0-4.5 | Ferroxcube |
| 3C95 | 4.0-4.5 | Ferroxcube |
| 3C97 | 4.5-5.0 | Ferroxcube |
| 3F3 | 4.0 | Ferroxcube |
| 3F4 | 4.0 | Ferroxcube |
| N87 | 4.0-4.5 | TDK |
| N97 | 4.0-4.5 | TDK |
| N49 | 4.0 | TDK |
| PC40 | 4.0 | TDK |
| PC95 | 4.0 | TDK |

**Note:** Ferrites have low thermal conductivity compared to metals, leading to significant temperature gradients in the core.

### Copper Wire

| Property | Value | Notes |
|----------|-------|-------|
| Thermal Conductivity | 385-400 W/(m·K) | @ 20°C, decreases with temperature |
| Electrical Resistivity | 1.68×10⁻⁸ Ω·m | @ 20°C (annealed) |
| Temp. Coefficient (α) | 0.00393 /°C | For resistance calculation |
| Specific Heat | 385 J/(kg·K) | |
| Density | 8960 kg/m³ | |

### Wire Insulation (Enamel)

| Type | Thickness [μm] | k [W/(m·K)] | Max Temp [°C] |
|------|---------------|-------------|---------------|
| Polyurethane (UEW) | 20-30 | 0.25 | 130-155 |
| Polyester (PEW) | 25-35 | 0.24 | 155 |
| Polyimide (AIW) | 30-50 | 0.35 | 200-220 |

Insulation adds significant thermal resistance in the transverse direction.

### Air Properties

| Property | @ 25°C | @ 50°C | @ 100°C |
|----------|--------|--------|---------|
| Density [kg/m³] | 1.184 | 1.093 | 0.946 |
| k [W/(m·K)] | 0.0261 | 0.0278 | 0.0314 |
| Prandtl Number | 0.71 | 0.71 | 0.71 |
| Kinematic Viscosity [m²/s] | 15.7×10⁻⁶ | 17.9×10⁻⁶ | 23.1×10⁻⁶ |

### Bobbin Materials

| Material | k [W/(m·K)] | Max Temp [°C] |
|----------|-------------|---------------|
| Phenolic | 0.2-0.3 | 150 |
| PBT (Polybutylene Terephthalate) | 0.2-0.25 | 140 |
| PA66 (Nylon) | 0.25-0.3 | 130 |
| PET | 0.24 | 120 |

---

## References

### Heat Transfer Fundamentals

1. **Incropera, F. P., & DeWitt, D. P. (2002)**. Fundamentals of Heat and Mass Transfer (6th ed.). Wiley.
   - Chapter 1: Introduction
   - Chapter 3: One-Dimensional, Steady-State Conduction
   - Chapter 7: External Convection
   - Chapter 9: Natural Convection

2. **Churchill, S. W., & Chu, H. H. S. (1975)**. Correlating equations for laminar and turbulent free convection from a vertical plate. *International Journal of Heat and Mass Transfer*, 18(11), 1323-1329.
   - Source of the widely-used Churchill-Chu correlation for natural convection

### Magnetic Component Thermal Modeling

3. **Kyaw, P. T., et al. (2018)**. Thermal modeling of litz wire windings using homogenization techniques. *IEEE Transactions on Magnetics*, 54(11), 1-5.
   - Anisotropic thermal conductivity in windings
   - k_longitudinal ≈ 150-200 W/(m·K), k_transverse ≈ 0.5-2 W/(m·K)

4. **López, I., et al. (2019)**. Anisotropic thermal conductivity in magnetic component windings. *IEEE Transactions on Power Electronics*, 34(4), 3754-3763.
   - Comprehensive study of effective thermal conductivity
   - Gap effects and contact resistance

5. **Mukosiej, D., et al. (2022)**. Thermal modeling of high-frequency magnetic components using homogenization techniques. *IEEE Transactions on Power Electronics*, 37(2), 2156-2169.
   - Multi-scale modeling approaches
   - Litz wire thermal modeling

6. **Sullivan, C. R. (2022)**. Power Magnetics for Power Electronics: A Guide to Design and Applications. Springer.
   - Chapter 6: Thermal Design
   - Practical thermal management guidelines

### Industry Standards

7. **IEC 60317** Specifications for particular types of winding wires
   - Insulation thickness specifications
   - Thermal class ratings

8. **JEDEC JESD51** Methodology for the Thermal Measurement of Component Packages
   - Thermal measurement standards
   - Test board specifications

9. **MIL-STD-883** Test Methods and Procedures for Microelectronics
   - Method 1012: Thermal Characteristics

### Online Resources

10. **Ferroxcube Datasheets** - https://www.ferroxcube.com/
    - Thermal conductivity data for ferrite materials

11. **TDK Datasheets** - https://www.tdk.com/
    - Ferrite material properties

12. **NIST Chemistry WebBook** - https://webbook.nist.gov/
    - Air thermophysical properties

---

## Implementation Notes

### Numerical Stability

- Temperatures are solved in Celsius, but radiation calculations use Kelvin
- Convergence tolerance typically 0.1°C
- Maximum iterations: 100 (usually converges in 10-20)

### Solver Performance

- System is typically sparse (each node connects to few neighbors)
- For N turns with 2 nodes each: ~2N equations
- Solve time: O(N^1.5) for sparse direct solver

### Accuracy Considerations

1. **Conduction through contacts**: Contact resistance not modeled; assumes perfect contact
2. **Convection coefficients**: Empirical correlations have ±20% uncertainty
3. **Material properties**: Temperature-dependent k is approximated as constant
4. **Geometry**: Round wires approximated as rectangular for quadrant calculation

---

## File Organization

```
src/physical_models/
├── Temperature.h          # Main API and configuration
├── Temperature.cpp        # Implementation
├── TemperatureRing.h      # Two-leg core (ring) description, private
├── TemperatureRing.cpp    # Two-leg core network: trigger, core nodes and links, loss split, window share
├── ThermalNode.h          # Node and resistance structures
├── ThermalNode.cpp        # Node methods and utilities
└── ThermalResistance.h    # Heat transfer calculations

docs/thermal/
├── ARCHITECTURE.md              # High-level architecture
├── THERMAL_MODEL_DOCUMENTATION.md # This file
├── THERMAL_MODEL_ANALYSIS.md     # Literature review
└── thermal_resistance_models.md  # Resistance formulas
```

---

*Document Version: 1.0*
*Last Updated: February 2025*
*Maintainer: OpenMagnetics Team*
