# BioRT-HBV

BioRT-HBV is a reactive transport module that works with the semi-distributed rainfall-runoff model [HBV Light](https://www.geo.uzh.ch/en/units/h2k/Services/HBV-Model.html).
BioRT-HBV takes HBV Light simulated hydrologic states and fluxes to drive reactive transport processes.
The reaction processes are the same as in [BioRT-Flux-PIHM](https://github.com/PSUmodeling/MM-PIHM).

BioRT-HBV is open source software licensed under the MIT License.
All bug reports and feature requests should be submitted using the Issues page.

## What is new in version 2

- **Stream zone:** a fourth reactive zone with its own porosity, depth, passive water storage, initial chemistry and, optionally, kinetic reactions.
- **Soil gas efflux:** gas exchange between the shallow zone and the atmosphere.
- **Stream gas efflux:** gas exchange between the stream and the atmosphere, with optional scaling of stream area with discharge.
- **Surface zone passive water storage:** water retained in the surface zone that mixes with incoming water and can react at every time step.
- **`GasExchange` reaction type:** exchange between a soil gas and its dissolved form.
- **More output:** all species are printed for the surface zone, along with stream reaction rates and gas efflux rates.

## Usage

The following guide applies to UNIX (include MacOS) systems.

### Compiling BioRT-HBV

#### Linux/MacOS
##### Using GNU Make
After downloading the BioRT-HBV source code, go into the `BioRT-HBV` directory.
Use the command

```shell
make all
```

to install CVODE library (required by BioRT-HBV) and compile BioRT-HBV executable.

If you already have CVODE v2.9.0 installed, you can edit the Makefile and point `CVODE_PATH` to your `CVODE` directory, and use

```shell
make biort
```

to compile BioRT-HBV.

When installation succeeds, you should see a `biort` executable in your `BioRT-HBV` directory.

##### Usign 

#### Windows
##### Using Cygwin
To compile BioRT-HBV for Windows using Cygwin, ensure that you have installed CMake and Make through Cygwin. Then, in a Cygwin terminal in the source directory, run the following commands in the source code directory to build using CMake:

```bash
mkdir build
cd build
cmake ..
cmake --build . -j4
```

If compilation was successful, the file `biort.exe` should be in the `BioRT-HBV` directory, and the model is then ready to use.

##### Using a Microsoft Visual Compiler (not Cygwin)
To build BioRT-HBV for Windows, ensure that you have a C compiler and CMake installed on your local machine through Visual Studio. Then in a Powershell terminal, run:
```shell
mkdir build
cd build
cmake .. 
cmake --build . --config Release
```

If successfully compiled, the executable `biort.exe` should be in the `BioRT-HBV` directory.

### Windows - without compiling
To directly run the BioRT-HBV model on your system, unzip "Biort_HBV_v2_windows_exe.zip". There will be "biort.exe" file and "input" folder inside "Biort_HBV_v2_windows_exe" folder. 
Navigate to the folder "Biort_HBV_v2_windows_exe" on your command prompt and you can run the model using the command "biort xxx", where xxx is a subfolder of "input" folder containing the input files for the study site user wants to model.

### Preparing input files

The BioRT-HBV model requires six input files, including HBV Light model input and output files.


Each simulation has its own sub-directory in the `input` directory. Avoid white spaces in its name.

| File | Needed | Contents |
|---|---|---|
| `Parameter.xml` | Always | HBV Light parameters |
| `Results.txt` | Always | HBV Light results |
| `cdbs.txt` | Always | Chemical database |
| `chem.txt` | Always | Model controls, species and reactions |
| `cini.txt` | Always | Precipitation chemistry, initial conditions and reaction parameters |
| `soil.txt` | Always | Porosity, passive water storage and depth of each zone |
| `precipchem.txt` | If `PRECIPCHEM` is 1 | Time series of precipitation chemistry |
| `Numexp_precipchem.txt` | If `NUMEXP` is 1 | Precipitation chemistry for the numerical experiment |
| `Numexp_Results.txt` | Optional, if `NUMEXP` is 1 | HBV Light results for the numerical experiment |
| `cini_gas.txt` | If `SOIL_GAS_EFFLUX` or `STREAM_GAS_EFFLUX` is 1 | Gas efflux parameters |

In `chem.txt`, `cini.txt`, `soil.txt` and `cini_gas.txt`, lines starting with `#` are comments.

The `input` directory contains seven examples: `Carbon_W9_SleepersRiver`, `Nitrogen_W9_SleepersRiver`, `Konza`, `East_River`, `East_River_soil_CO2_efflux`, `East_River_soil_and_stream_CO2_efflux`, and `East_River_soil_and_stream_CO2_efflux_with_streamrespiration`,
Stream reactions and gas efflux are turned off in the first four, `East_River_soil_CO2_efflux` has soil CO2 efflux enabled, `East_River_soil_and_stream_CO2_efflux` has both soil and stream CO2 efflux enabled, and `East_River_soil_and_stream_CO2_efflux_with_streamrespiration` has both soil and stream CO2 efflux enabled with stream respiration reactions activated.


#### Input files from HBV Light

Before running the BioRT-HBV model, users should first run the HBV Light model for their watersheds of interest.
The parameters used for the HBV Light simulation should be saved.
After HBV Light simulations, create a sub-directory in the `BioRT-HBV` `input` directory.
White spaces should be avoided when naming the sub-directory.
Then put the saved parameter file and `Results.txt` to the created sub-directory.
The parameter file should be renamed to `Parameter.xml`.

Four additional files, `cdbs.txt`, `chem.txt`, `cini.txt`, and `soil.txt` are required for the BioRT-HBV model.

#### Chemical database file

The chemical database, `cdbs.txt`, has the exactly same format as CrunchFlow and BioRT-Flux-PIHM database files.
For a complete description on the CrunchFlow's database file, please refer to CrunchFlow user's manual.


The reaction types that can be used in the mineral kinetics section are `tst` and  `monod` 
Rate constants are read from `cini.txt`, not from the database.

#### Chemical model control file

The chemical model control file, `chem.txt`, follows the reactive transport code CrunchFlow input file structure.

The first block provides parameters to control the reactive transport module:


| Parameter | Description |
|---|---|
| `RECYCLE` | Number of times to recycle the HBV Light results for spin-up. The model runs `RECYCLE` + 1 times. If `NUMEXP` is 1, the numerical experiment is the last of these runs. |
| `ACTIVITY` | 0: no activity correction. 1: Debye-Huckel equation. |
| `TRANSPORT_ONLY` | 0: reactions on. 1: transport only. |
| `SF_REACTION` | 0: surface zone reactions off. 1: on. |
| `STREAM_REACTION` | **New.** 0: stream zone reactions off. 1: on. |
| `SOIL_GAS_EFFLUX` | **New.** 0: soil gas efflux off. 1: on. |
| `STREAM_GAS_EFFLUX` | **New.** 0: stream gas efflux off. 1: on. |
| `PRECIPCHEM` | 0: constant precipitation chemistry from `cini.txt`. 1: time series from `precipchem.txt`. |
| `NUMEXP` | 0: normal mode. 1: run a numerical experiment after the warm-up, using `Numexp_precipchem.txt`. Use with `PRECIPCHEM` set to 1. |
| `TEMPERATURE` | Temperature (&deg;C) used to select equilibrium constants. It must match a temperature point in `cdbs.txt`. |
| `STEP_SIZE` | Time step of the input data (s), for example 86400 for daily data. |

The `PRIMARY_SPECIES` block lists all primary species to be simulated.
The `SECONDARY_SPECIES` block lists all secondary species the users would like to track.
The `MINERAL_KINETICS` block lists all kinetic mineral reactions.
This block follows a similar format as the corresponding block in CrunchFlow input file. List them in the same order as the minerals in `PRIMARY_SPECIES`.

#### Chemical initial condition file


This file has five blocks, in this order:

- `PRECIPITATION`: precipitation
- `SF`: surface zone
- `SZ`: shallow zone
- `DZ`: deep zone
- `STREAM`: stream zone (**new**)

Every block must list all primary species.
The default units are mol&nbsp;L<sup>−1</sup> for aqueous concentrations (except pH), m<sup>3</sup>&nbsp;m<sup>−3</sup> for mineral volume fractions, m<sup>2</sup>&nbsp;g<sup>−1</sup> for specific surface area, and eq&nbsp;g<sup>−1</sup> for surface site density.

Minerals also need these parameters, in this order:

| Parameter | Description |
|---|---|
| `-ssa` | Specific surface area. For `GasExchange` reactions, the Henry's law constant. |
| `-logk` | Log<sub>10</sub> of the rate constant. It must be the same in the `SF`, `SZ`, `DZ` and `STREAM` blocks. |
| `-Q10` | Temperature dependence, relative to 20&nbsp;&deg;C. Set to 1 to turn it off. |
| `-SW_threshold` | Degree of saturation at which the reaction rate is highest. |
| `-SW_exp` | Shape of the soil moisture dependence. Set to 0 to turn it off. |
| `-n_alpha` | Water table depth dependence. Set to 0 to turn it off. |

In each zone, the mineral volume fractions must not add up to more than 1 − porosity.

#### Soil parameter file


| Parameter | Unit | Description |
|---|---|---|
| `POROSITY_SF` | m<sup>3</sup>&nbsp;m<sup>−3</sup> | Surface zone porosity |
| `POROSITY_SZ` | m<sup>3</sup>&nbsp;m<sup>−3</sup> | Shallow zone porosity |
| `POROSITY_DZ` | m<sup>3</sup>&nbsp;m<sup>−3</sup> | Deep zone porosity |
| `POROSITY_STREAM` | m<sup>3</sup>&nbsp;m<sup>−3</sup> | **New.** Stream zone porosity |
| `WS_PASSIVE_SF` | mm | **New.** Surface zone passive water storage |
| `WS_PASSIVE_SZ` | mm | Shallow zone passive water storage (minimum 1 mm) |
| `WS_PASSIVE_DZ` | mm | Deep zone passive water storage (minimum 1 mm) |
| `WS_PASSIVE_STREAM` | mm | **New.** Stream zone passive water storage |
| `DEPTH_SF` | mm | Surface zone depth |
| `DEPTH_SZ` | mm | Shallow zone depth |
| `DEPTH_DZ` | mm | Deep zone depth |
| `DEPTH_STREAM` | mm | **New.** Stream zone depth |

Passive water storage is added to the simulated water storage at every time step.
Set `WS_PASSIVE_SF` and `WS_PASSIVE_STREAM` to 0 for no passive storage in those zones.

The water in a zone must fit in its pore space (depth &times; porosity).
The model stops if the shallow, deep or stream zone exceeds this limit, and prints a warning if the surface zone passive storage does.
For the stream zone, the water is `WS_PASSIVE_STREAM` + Q0 + Q1 + Q2.



#### Gas efflux file (`cini_gas.txt`)

This file is new in version 2. It has two blocks, `SOIL_EFFLUX` and `STREAM_EVASION`.
Both blocks are required, and both must list the same gases, even if only one type of efflux is turned on.

The template below shows the layout. Replace each `<...>` with a number.

```text
SOIL_EFFLUX
CO2(*g)  -atmos <ppm>  -D <value>  -KH <value>  -Q10 <value>  -SW_threshold <value>  -SW_exp <value>

STREAM_EVASION
CO2(*g)  -atmos <ppm>  -k <value>  -KH <value>  -Q10 <value>  -Q_threshold <value>  -Q_exp <value>  -area <value>  -alpha <value>  -beta <value>
```

The model reads the values **by position**. The labels (such as `-D`) must be present, but their names are not checked.

| Label | Block | Description |
|---|---|---|
| `-atmos` | Both | Atmospheric concentration (ppm) |
| `-D*_soil` | Soil | Diffusion coefficient (m<sup>2</sup> per time step) |
| `-k_stream` | Stream | Gas transfer velocity (m per time step) |
| `-K_Henry` | Both | Henry's law constant (mol&nbsp;L<sup>−1</sup>&nbsp;atm<sup>−1</sup>) |
| `-Q10` | Both | Temperature dependence, relative to 20&nbsp;&deg;C. Set to 1 to turn it off. |
| `-SW_threshold`, `-SW_exp` | Soil | Soil moisture dependence. Set `-SW_exp` to 0 to turn it off. |
| `-Q_threshold`, `-Q_exp` | Stream | Dependence on how full the stream zone is. Set `-Q_exp` to 0 to turn it off. |
| `-catchment_area` | Stream | Catchment area, in km<sup>2</sup>) |
| `-area_gamma`, `-area_epsilon` | Stream | Stream area = gamma &times; Q<sup>epsilon</sup>, where Q = Q0 + Q1 + Q2 (mm per time step) |

Requirements:

- Gas names must end in `(g)` or `(*g)` and match a mineral name in `chem.txt` exactly.
- The dissolved form, such as `CO2(aq)` for `CO2(*g)`, must be listed as a primary or secondary species in `chem.txt`.
- Use the same `-atmos` and `-KH` values in both blocks. 
- `-D` must be greater than 0 for either type of efflux to be calculated, including stream efflux on its own.

##### How efflux is calculated

At each time step, the dissolved gas concentration *C* moves toward equilibrium with the atmosphere:

*C*<sub>new</sub> = *C*<sub>atm</sub> + (*C*<sub>old</sub> − *C*<sub>atm</sub>) &times; exp(−*v* / *h*)

- *C*<sub>atm</sub> is the atmospheric concentration multiplied by the Henry's law constant.
- *h* is the depth of water in the zone (m).
- For soil, *v* = (*D* / *L*) &times; *f*(temperature) &times; *f*(soil moisture), where *L* is the shallow zone depth plus the snow water storage (m).
- For the stream, *v* = *k* &times; (stream area / catchment area) &times; *f*(temperature) &times; *f*(stream water).

A positive efflux rate means gas is lost to the atmosphere. A negative rate means gas is taken up.



### Running BioRT-HBV

Now you can run BioRT-HBV models using:

```shell
$ ./biort [-vV] <input directory>
```

where `<input directory>` is the input directory name of your choice,
and `[-v]` is an optional parameter to turn on verbose mode.

The `-V` parameter will display model version.
Note that model will quit after displaying the version information.
No simulation will be performed when using the `-V` parameter.




### Output files

Results are written to the `output` directory as `<input directory>_results_<simulation_time>.txt`.
If `NUMEXP` is 1, the numerical experiment is written to `<input directory>_results_numexp_<simulation_time>.txt`.

The first line shows the column names and the second line shows the units. Each column name is a species name followed by one of these suffixes:

| Suffix | Description | Unit |
|---|---|---|
| `_SNOW` | Snow concentration | mol L<sup>−1</sup> |
| `_SF` | Surface zone and Q0 flow concentration | mol L<sup>−1</sup> |
| `_SZ` | Shallow zone and Q1 flow concentration | mol L<sup>−1</sup> |
| `_DZ` | Deep zone and Q2 flow concentration | mol L<sup>−1</sup> |
| `_riv` | Stream concentration | mol L<sup>−1</sup> |
| `_rate_SF` | Surface zone reaction rate | mol m<sup>−2</sup> per time step |
| `_rate_SZ` | Shallow zone reaction rate | mol m<sup>−2</sup> per time step |
| `_rate_DZ` | Deep zone reaction rate | mol m<sup>−2</sup> per time step |
| `_rate_riv` | **New.** Stream zone reaction rate | mol m<sup>−2</sup> per time step |
| `_efflux_rate_SZ` | **New.** Soil gas efflux rate, per unit of catchment area | mol m<sup>−2</sup> per time step |
| `_efflux_rate_riv` | **New.** Stream gas efflux rate, per unit of catchment area | mol m<sup>−2</sup> per time step |

In transport only mode, only aqueous primary species are printed, and there are no reaction rates.
Efflux columns are printed only when that type of efflux is turned on.
A rate of `-999` means that no rate was calculated, for example an efflux rate for a mineral that is not a gas.

### Updating version 1 input files

To run a version 1 simulation in version 2:

1. In `chem.txt`, add `STREAM_REACTION`, `SOIL_GAS_EFFLUX` and `STREAM_GAS_EFFLUX`, in that order, between `SF_REACTION` and `PRECIPCHEM`.
2. In `cini.txt`, add a `STREAM` block after the `DZ` block.
3. In `soil.txt`, add `POROSITY_STREAM`, `WS_PASSIVE_SF`, `WS_PASSIVE_STREAM` and `DEPTH_STREAM`, in the positions shown in [Soil parameter file](#soil-parameter-file-soiltxt).

To leave the new features off, set the three new `chem.txt` parameters, `WS_PASSIVE_SF` and `WS_PASSIVE_STREAM` to 0. `POROSITY_STREAM` and `DEPTH_STREAM` must still be large enough to hold the highest streamflow.

