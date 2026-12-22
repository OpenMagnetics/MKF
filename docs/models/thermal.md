# Coretemperature

*Auto-generated from `CoreTemperature.h` with comprehensive documentation*

Thermal management is critical for magnetic component reliability. MKF provides models for:
- Core temperature rise from core losses
- Winding hot-spot temperature
- Thermal resistance estimation

Temperature affects:
- Core losses (Steinmetz parameters are temperature-dependent)
- Winding resistance (copper has +0.39%/°C temperature coefficient)
- Saturation flux density (decreases with temperature)
- Component lifetime (every 10°C reduces life by ~50%)

## Available Models

### Maniktala

Maniktala's empirical formula for temperature rise:

$$\Delta T = \left(\frac{P_{total}}{A_{surface}}\right)^{0.833}$$

Where:
- $P_{total}$ is total power loss (W)
- $A_{surface}$ is effective cooling surface area (cm²)
- Result is temperature rise in °C

**Simple and practical** for initial estimates and design iteration.

**Reference:** Maniktala, S. "Switching Power Supplies A-Z." Newnes, 2012.

**Validation Error:** 24.8% mean deviation

**Reference:** [Maniktala, S. 'Switching Power Supplies A-Z.' Newnes, 2012](https://www.elsevier.com/books/switching-power-supplies-a-z/maniktala/978-0-12-386533-5)

### Kazimierczuk

Kazimierczuk's thermal model separates core and winding contributions:

$$\Delta T_{core} = R_{th,core} \cdot P_{core}$$
$$\Delta T_{winding} = R_{th,winding} \cdot P_{winding}$$

Thermal resistances are calculated from geometry and material properties.
More accurate than empirical formulas but requires more parameters.

**Reference:** Kazimierczuk, M.K. "High-Frequency Magnetic Components." Wiley, 2014.

**Validation Error:** 25.8% mean deviation

**Reference:** [Kazimierczuk, M.K. 'High-Frequency Magnetic Components.' Wiley, 2014](https://www.wiley.com/en-us/High+Frequency+Magnetic+Components%2C+2nd+Edition-p-9781118717790)

### TDK

TDK's thermal models are empirically derived from extensive testing of their
ferrite cores. Provides manufacturer-specific accuracy for TDK materials.

**Validation Error:** 51.5% mean deviation

**Reference:** [TDK Ferrites and Accessories Application Notes](https://www.tdk-electronics.tdk.com/download/531372/4730039e8720de4e83e3e32614ca3efc/ferrites-magnetic-design-tool.pdf)

### Dixon

Dixon's thermal resistance approximation for pot cores and similar shapes:

$$R_{th} \approx \frac{50}{A_{surface}^{0.7}}$$ (°C/W)

Where $A_{surface}$ is in cm².

**Validation Error:** 24.6% mean deviation

**Reference:** [Dixon, L. 'Magnetics Design for Switching Power Supplies.' Texas Instruments](https://www.ti.com/lit/ml/slup123/slup123.pdf)

### Amidon

Amidon's thermal data is empirically derived for their iron powder and ferrite cores.
Useful when designing with Amidon (Micrometals) materials.

**Validation Error:** 25.4% mean deviation

**Reference:** [Amidon Corp. Technical Specifications](https://www.amidoncorp.com/specs/)

## Model Comparison

| Model | Error | Reference |
|-------|-------|-----------|
| Maniktala | 24.8% | [Link](https://www.goodreads.com/book/show/12042906-switching-power-supplies-a-z) |
| Kazimierczuk | 25.8% | [Link](https://www.goodreads.com/book/show/18861402-high-frequency-magnetic-components) |
| TDK | 51.5% | [Link](https://www.tdk-electronics.tdk.com/download/531536/badc7640e8213233c951b4540e3745e2/) |
| Dixon | 24.6% | [Link](https://www.ti.com/lit/ml/slup076/slup076.pdf?ts=1679429443086) |
| Amidon | 25.4% | [Link](https://www.amidoncorp.com/product_images/specifications/1-38.pdf) |

## Thermal Model Selection

| Application | Recommended | Notes |
|-------------|-------------|-------|
| Quick estimates | Maniktala | Simple, conservative |
| Detailed analysis | Kazimierczuk | Separates loss sources |
| TDK cores | TDK | Manufacturer data |
| Worst-case | Use lowest thermal resistance estimate | Safety margin |

**Thermal Resistance Models:**
The thermal resistance between core/winding and ambient depends on:
- Cooling method (natural convection, forced air, heat sink)
- Surface treatment (painted, bare, potted)
- Mounting orientation (vertical, horizontal)
- Ambient temperature and altitude

**Design Margin:** Add 10-15°C margin for component reliability.

## Usage

```cpp
#include "physical_models/CoreTemperature.h"

// Create a specific model
auto model = OpenMagnetics::CoreTemperatureModel::factory(
    OpenMagnetics::CoreTemperatureModels::MANIKTALA
);

// Or use the default model
auto model = OpenMagnetics::CoreTemperatureModel::factory();
```

## Configuring Default Model

```cpp
auto& settings = OpenMagnetics::Settings::GetInstance();
// settings.set_coretemperature_model(OpenMagnetics::CoreTemperatureModels::...);
```

## Two-Leg Cores in the Node Network

The models above give one temperature rise for the whole part. The node network (`Temperature`, see
`docs/thermal/THERMAL_MODEL_DOCUMENTATION.md`) gives a temperature per turn, per layer and per core section. A core
of family U, UI, UR, UT or C runs on its own ring network there:

- **Both legs and both yokes at their real positions**, full depth, one node each. The core loss is split by
  section volume, weighted by `(Ae / area)^2.5`, since one flux runs around the ring.
- **0, 1 or 2 coils**, one per leg, equal or not. Each coil is built on its own leg, from its own bobbin record:
  one side faces the window, the rest faces the room.
- **One link between the coils**, across the window, between their facing layers. It carries no heat when the
  coils are equal. Turn-to-turn and layer links stay inside each coil.
- **Radiation across the window** uses one view factor per facing envelope (aligned parallel rectangles); the
  rest leaves through the window's open ends. Touching fronts get no radiation link.
- Three-leg cores (E, ETD, PQ, RM, EP and the like) keep the concentric network, unchanged.

**What it does not credit.** It assumes the former fits its leg closely and the part is vacuum varnished, so the
former's wall is the whole path to the leg. MKF has no varnish setting, so the windings get no varnish credit:
the result errs hot.

**What it leaves out.** A flanged former has no flange node: the flange's cooling overhang is not modelled. The
window is closed: nothing in it convects, and the core's window faces do not count as exterior. With full
windows that reads about 3 % hot at the hottest node; an emptier window errs more.

**Plausible range.** The tests check the code against its formulas, not the formulas. On a large UI transformer
with two equal coils, networks from about 4 % below to 11 % above the computed hottest-node rise pass every rule.
Only a measured heat run can narrow that.
