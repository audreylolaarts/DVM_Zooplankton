Zooplankton Diel Vertical Migration

Animated drawings of *Daphnia* diel vertical migration in Trout Lake, Wisconsin, made during the 2026 Drawing Water residency at Trout Lake Station.

Live site: https://audreylolaarts.github.io/DVM_Zooplankton/

- `index.html` is the landing page, with two dropdown menus: Drawings and Context.
- `context.html` gives background about the project. 
- `sources.html` lists full citations for the model and every dataset.
- `dvm_lake_live_data.html` (Live Buoy Data) is driven by the Trout Lake buoy.
- `dvm_lake_timeline.html` (Lake Through Time) plays the Trout Lake record from 1981 to 2025, one week per day-night cycle, with ice cover on the real dates. Its data are in `timeline_data.js`.
- `dvm_lake_sound.html` (Lake in Sound) plays the same timeline on piano. Each note is one Daphnia: depth sets the pitch, size sets the volume, and population sets how often notes play. Notes come from C major 13 by day and F major 13 by night. The piano samples are in `piano/`.

Sources

- Model: DaphniaDVM by Bennett McAfee, ported to JavaScript with permission. McAfee, B. J. 2021. Programming Simulations of Diel Vertical Migration Behavior of Zooplankton. Lawrence University Honors Projects 157. https://lux.lawrence.edu/luhp/157. As in the original model, each size class is spread around its optimal depth as a normal distribution with a standard deviation of 3.84 m.
- Live data: [Trout Lake Buoy Live Data](https://uwcfl.github.io/buoy-viewer/trout.html), UW-Madison Center for Limnology. These data are not quality controlled.
- Chlorophyll: Magnuson, J.J., S.R. Carpenter, and E.H. Stanley. 2025. North Temperate Lakes LTER: Chlorophyll - Trout Lake Area 1981 - current ver 33. Environmental Data Initiative. https://doi.org/10.6073/pasta/659e43f4796f71e3a37673a0f2d7a77a (Accessed 2026-10-09). Median chlorophyll by depth for the current month in Live Buoy Data; weekly profiles in the timeline drawings.
- Water temperature: Magnuson, J.J., S.R. Carpenter, and E.H. Stanley. 2026. North Temperate Lakes LTER: Physical Limnology of Primary Study Lakes 1981 - current ver 38. Environmental Data Initiative. https://doi.org/10.6073/pasta/eeaa2a029eda1683f004d06da5d8d808 (Accessed 2026-10-09).
- Ice: Magnuson, J.J., S.R. Carpenter, and E.H. Stanley. 2026. North Temperate Lakes LTER: Ice Duration - Trout Lake Area 1981 - current ver 32. Environmental Data Initiative. https://doi.org/10.6073/pasta/d2c65ae81f95dd29cc6568344621680c (Accessed 2026-10-09).
- Wind and sunlight: Magnuson, J.J., S.R. Carpenter, and E.H. Stanley. 2026. North Temperate Lakes LTER: Meteorological Data - Woodruff Airport 1989 - current ver 41. Environmental Data Initiative. https://doi.org/10.6073/pasta/ef5fbb5faa65e57449de0faeff8b497f (Accessed 2026-10-09). Hourly data.
- Fish: Magnuson, J., S. Carpenter, and E. Stanley. 2025. North Temperate Lakes LTER: Pelagic Prey - Sonar Data 2001 - current ver 36. Environmental Data Initiative. https://doi.org/10.6073/pasta/7ba35a0a5f23fd0fcc7039187a0fbd91 (Accessed 2026-10-09). The Interval Density table gives zooplankton-eating fish per 1,000 m³ by depth, which are the model's predator units.
- Piano: Salamander Grand Piano V3 (Yamaha C5) by Alexander Holm, CC-BY 3.0 (https://creativecommons.org/licenses/by/3.0/), via https://github.com/Tonejs/audio. The license text is in `piano/LICENSE-Salamander.txt`.
- Zooplankton: NTL LTER, E.H. Stanley, S.R. Carpenter, and J.J. Magnuson. 2026. North Temperate Lakes LTER: Zooplankton - Trout Lake Area 1982 - current ver 42. Environmental Data Initiative. Monthly Daphnia density sets the dot count, and measured lengths set the size mix.
- Lake volume: Trout Lake, 0.240 km³ (Wisconsin DNR).
