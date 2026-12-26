# TES Sizer

**Choose and size thermal energy storage in Python.** Say how much heat or cooling you need, at what temperature and for how long. TES Sizer tells you which materials work, how much you need, how big the store is and how large the heat exchanger has to be.

It also works backwards: describe a store you already have and it tells you what it can deliver.

> TES Sizer covers phase change materials (PCMs) for now. More types of thermal energy storage are planned. See the [roadmap](#roadmap).

![Heat flow while charging, waiting and discharging](docs/images/heat-flow.svg)

**Contents:** [Install](#install) · [Quick start](#quick-start) · [Ways to use it](#ways-to-use-it) · [How the sizing works](#how-the-sizing-works) · [Settings](#settings) · [Checks and limits](#checks-and-limits) · [Data and sources](#data-and-sources) · [Roadmap](#roadmap)

## Install

You need Python 3.8 or newer. There is nothing else to install.

```
pip install git+https://github.com/YOUR-USERNAME/tessizer.git
```

Or download the repository, open a terminal in its folder and run `pip install .`

## Quick start

You need 18,000 kJ of heat at 40 °C over 2 hours, and have a 65 °C source to charge from:

```python
from tessizer import Store

store = Store("heating", delivery=40, source=65, energy=18000, hours=2,
              charge_hours=5, hold_hours=10)

print(store.fits()[:5])
```

```
Material                           Score   Melts  Freezes      kg  Litres  Growth  UA W/K  Change needed
Sodium acetate trihydrate (pure)      92      58       58      68      76    +6.3     150  none
Climator ClimSel C58                  83    57.7     54.7      79      81    +0.0     186  none
PLUSS savE HS58                       82    58.3     54.8      75      81    +3.2     192  none
Axiotherm ATS 58                      79    57.2     56.4      84      94    +4.0     171  none
Rubitherm SP58                        75    57.4       55      83      99    +5.3     180  none
```

Every result is an ordinary Python object:

```python
result = store.size("SP58")

result.mass              # kg of PCM
result.volume            # litres, the whole store
result.solid_volume      # litres of PCM when solid
result.liquid_volume     # litres of PCM when liquid
result.growth            # litres it grows by when it melts
result.ua_discharge      # W/K the heat exchanger needs
result.loss              # kJ leaked while waiting and discharging
result.pcm.citation      # where the data came from
```

Would you rather not write code? Run `python -m tessizer` and answer the questions.

## Ways to use it

### Pick a material

```python
store.best()       # the top match
store.fits()       # everything that works as it is
store.near()       # close, and what would have to change
store.rank()       # the whole database, best first
```

All four take the same filters, and results can be saved:

```python
store.fits(max_volume=300, max_risk="low", brand="Rubitherm", sort="volume")
store.fits().to_csv("results.csv")
```

### Cooling

```python
Store("cooling", delivery=12, source=-6, energy=50000, hours=6).best()
```

### Test a store you already have

```python
result = store.performance("SP58", mass=200, ua=500)
result.energy, result.power, result.discharge_hours
```

### Use your own heat exchanger

TES Sizer doesn't assume a shape for the heat exchanger. It gives you the UA you need. Work out the overall heat transfer coefficient U for your design and pass it in to get the area too. U can be a number:

```python
Store("heating", delivery=40, source=65, energy=18000, hours=2, overall_u=100)
```

or a function, if it changes as the PCM melts and freezes. This one is for flat plates with 30 mm of PCM between them, so a layer grows to 15 mm from each side:

```python
def plates(c):
    layer = 0.015 * c.changed
    return 1 / (1 / 200 + layer / c.conductivity)

Store("heating", delivery=40, source=65, energy=18000, hours=2, overall_u=plates)
```

Some materials have no published conductivity. If your function needs it, they are left out and named in `results.skipped`.

### Use functions for other settings

A function gets one argument, `c`, with the conditions at that moment.

```python
import math

def outdoors(c):
    return 10 + 8 * math.sin(2 * math.pi * c.hour / 24)

def box(c):
    return 6 * c.volume ** (2 / 3)          # surface of a cube

def log_mean(c):
    if c.process == "charging":
        return c.difference
    outlet = c.pcm_temperature - 40         # water leaves at 40 C
    inlet = c.pcm_temperature - 30          # and enters at 30 C
    return (inlet - outlet) / math.log(inlet / outlet)

Store("heating", delivery=40, source=65, energy=18000, hours=2,
      ambient=outdoors, surface=box, temperature_difference=log_mean)
```

### Change some values in the database

Replace only what you want. The rest still comes from the database, which isn't changed.

```python
from tessizer import find

store.size("SP58", latent_heat=225)                       # this once
Store("heating", delivery=40, source=65, energy=18000, hours=2,
      overrides={"SP58": {"latent_heat": 225}})           # everywhere in this store
mine = find("SP58").change(latent_heat=225)               # a copy to keep
```

### Add your own materials

You need a name, melting point, latent heat, and the density of both the solid and the liquid. Anything filled in for you is listed in `pcm.assumed`.

```python
from tessizer import PCM, add, load, template

add(PCM("My wax", melts=57, latent_heat=200, rho_solid=900, rho_liquid=800))

template("my_pcms.csv")        # a blank file to fill in
add(*load("my_pcms.csv"))
```

### Materials that melt over a range

138 materials use their measured melting and freezing curves. For your own, give points, a range or a phase diagram:

```python
from tessizer import glide, lever_rule

points = [(54, 0), (57, 0.5), (59, 1)]        # (temperature, liquid share)
even = glide(54, 59)

solidus = [(0, 0), (50, 0.8), (100, 1)]       # (temperature, composition)
liquidus = [(0, 0), (100, 1)]
mixture = lever_rule(0.4, solidus, liquidus)

PCM("My mixture", latent_heat=180, rho_solid=1000, rho_liquid=900, melting_curve=mixture)
```

### Rank them your own way

```python
store.rank(score=lambda r: -r.mass - 10 * r.temperature_change)
```

## How the sizing works

All temperatures are in °C and all energy in kJ. The formulas are written for heating. [Cooling](#cooling-1) is the same thing in reverse.

```mermaid
flowchart LR
    A[Your job] --> B[Which PCMs<br>can work?]
    B --> C[Energy<br>per kg]
    C --> D[Mass]
    D --> E[Volume and<br>surface]
    E --> F[Heat loss]
    F -->|not settled yet| D
    F -->|settled| G[Heat<br>exchanger]
    G --> H[Rank]
```

### 1. Which materials can work?

Heat only flows from hot to cold, so the PCM has to stay a margin away from both fluids.

```math
T_{low} = T_{delivery} + \Delta T_{margin} \qquad T_{high} = T_{source} - \Delta T_{margin}
```

A material fits if $T_{freeze} \ge T_{low}$ and $T_{melt} \le T_{high}$, and if the source isn't hotter than it can take.

| Symbol | Meaning | In code |
|---|---|---|
| $T_{delivery},\ T_{source}$ | Temperature you need, and the one you charge at | `delivery`, `source` |
| $\Delta T_{margin}$ | Smallest gap between PCM and fluid | `margin` |
| $T_{melt},\ T_{freeze}$ | Temperature where half has melted, or frozen | `pcm.melts`, `pcm.freezes` |
| $T_{low},\ T_{high}$ | Coldest and hottest the PCM gets | |

### 2. How much energy does 1 kg hold?

Many PCMs melt over a range of temperatures, and freeze at a lower one. The package follows the melting curve while charging and the freezing curve while discharging.

![Melting and freezing curves of SP58](docs/images/melting-curves.svg)

The energy held at temperature $T$ with a liquid share $X$ is

```math
h(T, X) = c_s\,(T - T_{melt}) + f X \left[ L + (c_l - c_s)(T - T_{melt}) \right]
```

and what you can use is the difference between full and empty:

```math
q = h(T_{high}, X_{high}) - h(T_{low}, X_{low})
```

The energy depends only on the state of the PCM, not on how it got there. So the heat that goes in while charging always matches the heat that comes out, plus the leaks.

| Symbol | Meaning | In code |
|---|---|---|
| $q$ | Usable energy, kJ/kg | |
| $L$ | Latent heat at the melting point, kJ/kg | `pcm.latent_heat` |
| $c_s,\ c_l$ | Specific heat of solid and liquid, kJ/kg·K | `pcm.cp_solid`, `pcm.cp_liquid` |
| $f$ | Share of the PCM that takes part in the phase change | `melt_fraction` |
| $X_{high}$ | Liquid share at $T_{high}$ on the melting curve, 0 to 1 | |
| $X_{low}$ | Liquid share at $T_{low}$ on the freezing curve, 0 to 1 | |

### 3. How much PCM, and how big is the store?

```math
m = \frac{E + E_{waiting} + E_{discharging}}{q} \qquad V = \frac{m}{\rho\,\varphi}
```

A bigger store leaks more, so it needs more PCM, which makes it bigger again. These steps repeat until the result settles.

| Symbol | Meaning | In code |
|---|---|---|
| $m$ | Mass of PCM, kg | `result.mass` |
| $E$ | Energy you asked for, kJ | `energy` |
| $E_{waiting},\ E_{discharging}$ | Heat leaked in those stages, kJ | `result.waiting_loss`, `result.discharging_loss` |
| $V$ | Volume of the whole store, m³ | `result.volume`, in litres |
| $\rho$ | Density of the lighter phase, kg/m³ | `pcm.density` |
| $\varphi$ | Share of the store that is PCM. The rest is heat exchanger, fluid and air. | `packing` |

The PCM changes volume as it melts. The store is sized for whichever is larger, solid or liquid:

```math
V_s = \frac{m}{\rho_s} \qquad V_l = \frac{m}{\rho_l} \qquad \Delta V = V_l - V_s
```

![SP58 as a solid and as a liquid](docs/images/growth.svg)

| Symbol | Meaning | In code |
|---|---|---|
| $\rho_s,\ \rho_l$ | Density of solid and liquid, kg/m³ | `pcm.rho_solid`, `pcm.rho_liquid` |
| $V_s,\ V_l$ | Volume of the PCM if all of it is solid, or liquid | `result.solid_volume`, `result.liquid_volume` |
| $\Delta V$ | Growth when all of it melts. Negative if it shrinks, like ice. | `result.growth` |

Leave at least this much free space in the store, especially if it is sealed.

### 4. How much heat leaks out?

```math
\dot{Q}_{leak} = U_{wall}\,S\,(T_{tank} - T_{ambient}) \qquad S = \frac{3\pi}{2} \left( \frac{4V}{\pi} \right)^{2/3}
```

$T_{tank}$ is the temperature of the store at that moment. It falls while the store waits, then stays level once the PCM starts to freeze.

![Store temperature through one cycle](docs/images/one-cycle.svg)

| Stage | Who makes up for the leak? | Effect |
|---|---|---|
| Charging | The source | Larger heat exchanger, more energy from the source |
| Waiting | The PCM | More PCM |
| Discharging | The PCM | More PCM |

| Symbol | Meaning | In code |
|---|---|---|
| $\dot{Q}_{leak}$ | Heat flow through the wall, W | `leak` |
| $U_{wall}$ | Heat transfer through the wall, W/m²·K | `insulation` |
| $S$ | Outside surface, m². The default is a cylinder as tall as it is wide. | `surface` |
| $T_{ambient}$ | Temperature around the store | `ambient` |

### 5. How big is the heat exchanger?

Each small amount of heat $m\,dh$ takes a time $dt$ to move:

```math
dt = \frac{m\,dh}{3.6\,\left( U A\,\Delta T \pm \dot{Q}_{leak} \right)} \qquad \Delta T = |T_{pcm} - T_{fluid}|
```

The sign is plus while discharging, as a leak empties the store faster, and minus while charging. Adding these times up along the curve gives the charge or discharge time. The package finds the $UA$ that matches the hours you asked for, and the harder of the two jobs sets the size:

```math
A = \frac{\max(UA_{charge},\ UA_{discharge})}{U} \qquad \text{for a constant } U
```

| Symbol | Meaning | In code |
|---|---|---|
| $U$ | Overall heat transfer coefficient, W/m²·K. You supply it. | `overall_u` |
| $A$ | Heat exchanger area, m² | `result.area` |
| $\Delta T$ | Gap that pushes the heat | `temperature_difference` |
| $T_{pcm},\ T_{fluid}$ | Temperature of the PCM, and of the source or delivery fluid | |
| $h$ | Energy per kg from step 2, kJ/kg | |
| $t$ | Time, hours. The 3.6 turns kJ per hour into W. | `hours`, `charge_hours` |

**Energy sets how much PCM you need. Time sets how big the heat exchanger is.**

![PCM and heat exchanger against discharge time](docs/images/energy-and-time.svg)

### 6. Which one is best?

```math
\text{score} = 100 \times \frac{0.5\,\dfrac{V_{best}}{V} + 0.3\,\dfrac{UA_{best}}{UA} + 0.2\,R}{1 + \dfrac{|\Delta T_{source}| + 2\,|\Delta T_{delivery}|}{10}}
```

$V_{best}$ and $UA_{best}$ are the smallest values among the materials that fit, and each ratio is at most 1. If you set U, areas are compared instead of UA. $R$ is 1 for low risk, 0.6 for medium and 0.2 for high. The $\Delta T$ terms are how far your temperatures would have to change, and are zero for a material that fits.

The weights and risk ratings are judgement, not physics. Change them with `weights=` or `score=`.

### Cooling

Everything runs in reverse. The source is colder than the delivery, charging freezes the PCM, discharging melts it, and heat leaks in instead of out. The share that doesn't take part in the phase change stays liquid instead of solid.

### Pressure

Pressure moves the melting point. The shift is estimated with the Clausius-Clapeyron equation:

```math
\frac{dT}{dp} = \frac{T_K \left( \dfrac{1}{\rho_l} - \dfrac{1}{\rho_s} \right)}{L}
```

$T_K$ is the melting point in kelvin, $\rho_l$ and $\rho_s$ are the liquid and solid densities, and $L$ is in J/kg. For ice this gives -0.075 °C per MPa. You can give a measured `melting_slope` instead.

### Worked example

Rubitherm SP58, for the job in the quick start, treated as if it melted at exactly 57.4 °C and froze at exactly 55.0 °C. You can follow this with a calculator.

| Step | Calculation | Result |
|---|---|---|
| Range | 40 + 5 and 65 - 5 | 45 to 60 °C |
| Energy per kg | 2 × (57.4 - 45) + 0.9 × 218 + 2 × (60 - 57.4) | 226.2 kJ/kg |
| First mass | 18,000 / 226.2 | 79.6 kg |
| Losses, once settled | 488 while waiting and 87 while discharging | 575 kJ |
| Mass | (18,000 + 575) / 226.2 | 82.1 kg |
| Volume | 82.1 / (1200 × 0.7) | 0.098 m³ |

```python
result = store.size("SP58", melting_curve=None, freezing_curve=None)
round(result.mass, 1)       # 82.1
```

With its real melting and freezing curves, it needs 83.3 kg.

## Settings

`print(store.assumptions())` lists these with their current values. Each can be a number or a function.

| Setting | Default | A function can use |
|---|---|---|
| `melt_fraction`, f | 0.9 | `c.pcm` |
| `packing`, φ | 0.7 | `c.pcm` |
| `margin` | 5 °C | `c.pcm` |
| `pressure` | 101.325 kPa, absolute | `c.pcm` |
| `overall_u` | not set | heat transfer values |
| `temperature_difference` | PCM minus fluid, °C | heat transfer values |
| `ambient` | 20 °C | `c.hour`, `c.stage` |
| `insulation` | 0.3 W/m²·K | leak values |
| `surface` | cylinder, m² | `c.volume`, `c.mass` |
| `leak` | from the three above, W | leak values |

- **Heat transfer values:** `c.pcm`, `c.process`, `c.melting`, `c.changed` (0 to 1), `c.pcm_temperature`, `c.fluid_temperature`, `c.difference`, `c.conductivity`
- **Leak values:** `c.stage`, `c.hour` (0 when charging ends), `c.temperature`, `c.ambient`, `c.volume`, `c.surface`, `c.mass`, `c.pcm` (None for the water tank comparison)

You also choose when the sizing has settled:

```python
job = dict(mode="heating", delivery=40, source=65, energy=18000, hours=2)

Store(**job, tolerance="0.1%")                         # relative, for everything
Store(**job, tolerance=5)                              # absolute, for everything
Store(**job, tolerance={"mass": 0.1, "loss": "1%"})    # one by one
```

**Units:** °C, kJ, kW, hours, kg, litres for `result.volume`, m³ for `c.volume`, m², W/K and kPa.

## Checks and limits

The tests compare the package with hand calculations and with a separate simulation that follows a store in small time steps. The two agree within 0.5% for heating and cooling. To run them:

```
pip install pytest
pytest
```

**It hasn't been compared with a real store yet.** Use it for early sizing and for narrowing down options, not as the only basis for a design.

- The PCM is treated as being at one temperature at a time, so your U has to include the resistance inside the PCM.
- Fluids stay at the delivery or source temperature unless you change `temperature_difference`.
- Every cycle runs from empty to full and back. Partial cycles aren't modelled.
- A material that melts over a range uses one latent heat for the whole range.
- Densities are taken at the melting point, and the pressure from a PCM growing in a sealed store isn't modelled.
- 31 materials have no published freezing point here and are assumed to freeze where they melt.
- 4 have no specific heat, so only their latent heat is counted.
- 11 have the same density for solid and liquid in their source, so their growth shows as zero.

## Data and sources

The database has 157 materials, melting from -62 to 306 °C. All of them have a density for both the solid and the liquid.

![Latent heat against melting point](docs/images/database.svg)

Values are copied from the sources below, not measured for this project. Where a source gives several latent heats, a measured value is used if there is one, and otherwise the lowest. Each material names its source and table or datasheet in `pcm.reference` and `pcm.citation`.

| Source | Materials | Licence of the source |
|---|---|---|
| Barz, T., Bres, A., Emhofer, J. (2022). *slPCMlib: A Modelica Library for the Prediction of Effective Thermal Material Properties of Solid/Liquid Phase Change Materials (PCM)*. Proceedings of Asian Modelica Conference 2022, Linköping Electronic Conference Proceedings 193. [doi:10.3384/ecp19363](https://doi.org/10.3384/ecp19363). [Data](https://github.com/AIT-TES/slPCMlib), taken there from Rubitherm, PLUSS, Croda, Axiotherm and Climator datasheets | 138 | BSD 3-Clause (data) |
| Martínez, F. R., Borri, E., Mani Kala, S., Ushak, S., Cabeza, L. F. (2025). *Phase change materials for thermal energy storage in industrial applications*. Heliyon 11(1), e41025. [doi:10.1016/j.heliyon.2024.e41025](https://doi.org/10.1016/j.heliyon.2024.e41025) | 6 | CC BY-NC 4.0 |
| Oró, E., de Gracia, A., Castell, A., Farid, M. M., Cabeza, L. F. (2012). *Review on phase change materials (PCM) for cold thermal energy storage applications*. Applied Energy. [doi:10.1016/j.apenergy.2012.03.058](https://doi.org/10.1016/j.apenergy.2012.03.058) | 4 | not confirmed |
| Höhlein, S., König-Haagen, A., Brüggemann, D. (2017). *Thermophysical Characterization of MgCl2·6H2O, Xylitol and Erythritol as Phase Change Materials*. Materials 10(4), 444. [doi:10.3390/ma10040444](https://doi.org/10.3390/ma10040444) | 2 | CC BY 4.0 |
| Tombrink, J., Bauer, D. (2022). *Demand-based process steam from renewable energy: Implementation and sizing of a latent heat thermal energy storage system based on the Rotating Drum Heat Exchanger*. Applied Energy 321, 119325. [doi:10.1016/j.apenergy.2022.119325](https://doi.org/10.1016/j.apenergy.2022.119325) | 2 | CC BY-NC-ND |
| Wang, G., Xu, C., Kong, W., Englmair, G., Fan, J., Wei, G., Furbo, S. (2021). *Review on sodium acetate trihydrate in flexible thermal energy storages: Properties, challenges and applications*. Journal of Energy Storage 40, 102780. [doi:10.1016/j.est.2021.102780](https://doi.org/10.1016/j.est.2021.102780) | 1 | CC BY 4.0 |
| Kim, M., Yu, J., Chea, G. (2014). *Fundamental study on development of latent heat storage material for waste heat recovery of biomass gasification*. Journal of the Korean Society of Marine Engineering 38(5), 533-540. [doi:10.5916/jkosme.2014.38.5.533](https://doi.org/10.5916/jkosme.2014.38.5.533) | 1 | not confirmed |
| Tamraparni, A., Rendall, J., Shen, Z., Hun, D., et al. (2025). *Experimental investigation on phase change material-based finned tube heat exchanger for thermal energy storage and building envelope thermal management*. Applied Thermal Engineering. [doi:10.1016/j.applthermaleng.2025.126490](https://doi.org/10.1016/j.applthermaleng.2025.126490) | 1 | not confirmed |
| [PureTemp](https://puretemp.com) 18 technical data sheet | 1 | manufacturer data |
| Engineering ToolBox, [ice](https://www.engineeringtoolbox.com/ice-thermal-properties-d_576.html) and [water](https://www.engineeringtoolbox.com/water-thermal-properties-d_162.html); FAO, [Some useful facts about water and ice](https://www.fao.org/4/T0713E/T0713E0c.htm) | 1 | reference data |

## Roadmap

- [x] Phase change materials for heating and cooling
- [ ] Comparison with published experiments
- [ ] Partial charging and discharging
- [ ] Cost
- [ ] Sensible storage, such as water tanks and packed beds
- [ ] Thermochemical storage

Measured data, corrections and ideas are welcome. Please open an issue, and include the source for any material data.

## Licence

The slPCMlib data is used under the BSD 3-Clause licence in [LICENSE-slPCMlib.txt](LICENSE-slPCMlib.txt). Other data belongs to the sources listed above and keeps their terms.
