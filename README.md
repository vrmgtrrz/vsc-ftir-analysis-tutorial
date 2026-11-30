# Vibrational Strong Coupling (VSC) FTIR Analysis Dashboard

An interactive Julia tool for loading, analyzing, and visualizing Fourier-Transform Infrared (FTIR) spectroscopy data from vibrational strong coupling experiments. No prior programming experience or code editor (such as VS Code) is required.

---

## 1. Prerequisites (One-Time Setup)

Before running the tools for the first time, install **Julia** on your laptop:

- **Windows:**
  - Open **PowerShell** or **Command Prompt** and run:
    ```powershell
    winget install Julialang.Juliaup -s winget
    ```
  - *Alternative:* Download and run the official Windows installer from [julialang.org/downloads](https://julialang.org/downloads/) (leave the default options checked so `julia` is added to your system PATH).
- **macOS:**
  - Open **Terminal** and run:
    ```bash
    brew install --cask julia
    ```
  - *Alternative:* Download the macOS `.dmg` installer from [julialang.org/downloads](https://julialang.org/downloads/) and drag Julia into your `Applications` folder.

---

## 2. Project Folder Structure

```text
vsc-ftir-analysis-tutorial/
├── data/                    # Place your active JASCO FTIR .csv files here
│   └── test_data/           # Reference dataset for troubleshooting & verification
├── output/                  # Exported PNG figures are saved here automatically
├── scripts/
│   ├── run_analysis.jl      # Main VSC dashboard & dispersion analysis pipeline
│   └── run_fit_check.jl     # 6-panel Gaussian/Lorentzian fit & residual diagnostic pipeline
├── src/
│   ├── loader.jl            # JASCO CSV parser, filename metadata reader, and label formatter
│   ├── analysis.jl          # Peak detection, LsqFit lineshape fitting, Q-factor, and dispersion fit
│   ├── plotting.jl          # Interactive GLMakie two-column VSC dashboard
│   └── fit_plotting.jl      # Interactive 6-panel lineshape & residual diagnostic figure
├── Project.toml             # Required Julia packages
├── Manifest.toml            # Locked package versions for reproducible setup
├── run_dashboard.bat        # Double-click launcher for main dashboard (Windows)
├── run_dashboard.command    # Double-click launcher for main dashboard (macOS)
├── run_fit_check.bat        # Double-click launcher for fit diagnostics (Windows)
└── run_fit_check.command    # Double-click launcher for fit diagnostics (macOS)
```

---

## 3. Preparing Your Data (`data/` Folder)

Export your spectra from the JASCO FTIR software as `.csv` files and place them directly inside the `data/` folder. To ensure the program automatically recognizes each measurement type, mirror/cavity type, spacer thickness, and incidence angle, name your files using this format:

```text
YYMMDD_Type_SampleName_SpacerThickness_AngleOrRemarks.csv
```

Place the mirror or cavity name (such as `DBR`, `Dichroic`, or `Gold`) immediately **between the solvent name and the spacer thickness**.

### Required Spectra (Use a Single Spacer Thickness per Run)

1. **Bare Molecular Sample (Absorbance):**
   - Example: `250422_Abs_1M_NH4SCN_DMF_CaF2_12-0um.csv`
   - `Type` must be `Abs`.
2. **Solvent-Only Cavity (Transmittance):**
   - Examples: `250213_Trans_DMSO_DBR_7-5um_00.csv` or `250422_Trans_DMSO_Dichroic_12-0um_00.csv`
   - `Type` must be `Trans`, include the mirror/cavity name (e.g., `DBR`, `Dichroic`, `Gold`) before the spacer thickness, and omit any molarity prefix (e.g., `1M_`).
3. **Vibrationally Strongly Coupled System (Angle-Resolved Transmittance):**
   - Examples:
     - `250422_Trans_1M_NH4SCN_DMF_DBR_7-5um_00.csv` ($0^\circ$)
     - `250422_Trans_1M_NH4SCN_DMF_DBR_7-5um_03.csv` ($3^\circ$)
     - `250422_Trans_1M_NH4SCN_DMSO_Dichroic_12-0um_06.csv` ($6^\circ$)
   - `Type` must be `Trans`, include a molarity prefix (such as `1M_` or `2M_`), place the mirror/cavity name before the spacer thickness, and include the incidence angle in degrees right after the spacer (`00`, `03`, `06`, etc.).

### Data Organization Notes

- **Spacer Thickness:** Use a hyphen `-` instead of a decimal point (e.g., `7-5um` for $7.5\,\mu\text{m}$).
- **Subfolders Are Ignored:** Only `.csv` files placed directly in `data/` are analyzed—subfolders such as `data/test_data/` or your own backup folders inside `data/` are ignored automatically.
- **Multiple Angle-Resolved Sets:** If you collect repeat angle sweeps (e.g., `..._7-5um_00.csv` for Set 1 and `..._7-5um_00_set2.csv` for Set 2), keep extra sets inside a subfolder in `data/` (such as `data/set2/`) and analyze **one set at a time** in the top-level `data/` folder. To switch sets, move the first set's coupled `.csv` files into a subfolder and move the second set's files into `data/`.

---

## 4. Downloading & Running the Tools

1. **Get the Project Folder:**
   - **From GitHub:** Click the green **`<> Code`** button at the top of the repository page, select **`Download ZIP`**, and extract the folder to your computer (or clone it via `git clone`).
2. **Prepare Your Environment & Data:**
   - Make sure **Julia is installed** (Section 1) and your `.csv` files are inside `data/` (Section 3). Both launchers below are standalone and can be run in any order:

### A. Main VSC Polariton Dashboard
- **Windows:** Double-click **`run_dashboard.bat`**.
- **macOS:** Double-click **`run_dashboard.command`**.

### B. Lineshape Fit & Residual Diagnostics (Optional)
- **Windows:** Double-click **`run_fit_check.bat`**.
- **macOS:** Double-click **`run_fit_check.command`**.

> **macOS First-Click Permission Note:** Because GitHub ZIP downloads do not always preserve executable permissions, if macOS says you do not have permission to run the `.command` file, open **Terminal**, `cd` into the project folder, and run:
> ```bash
> chmod +x run_dashboard.command run_fit_check.command
> ```
> If macOS shows an "unidentified developer" warning on the first double-click, right-click the file and select **Open**.

> **First-Time Launch Note:** The very first time you run either launcher, Julia will automatically download and precompile the required packages (`CSV`, `DataFrames`, `LsqFit`, and `GLMakie`) using `Project.toml` and `Manifest.toml`. This takes about **a few minutes**. Every launch afterward will start within seconds.

---

## 5. Using the Interactive Windows

### Main VSC Dashboard (`run_dashboard`)
- **Left Column (Spectral Waterfall):**
  - **Top:** Bare sample absorbance with its fitted lineshape overlay, showing the molecular resonance ($\omega_{\text{vib},0}$) and fitted linewidth ($\text{FWHM}$).
  - **Middle:** Solvent-only cavity transmittance with Lorentzian mode fits, showing each cavity mode frequency ($\omega$), $\text{FWHM}$, and quality factor ($Q$).
  - **Bottom:** All angle-resolved coupled cavity spectra stacked with a vertical offset, with the lower polariton (**LP**) and upper polariton (**UP**) peaks marked on the highlighted angle.
- **Right Column (Dispersion & Controls):**
  - **Polariton Dispersion Plot:** Displays measured **LP** and **UP** peak positions alongside the fitted coupled-oscillator dispersion curves, $\omega_{\text{vib},0}$, the fitted uncoupled cavity dispersion ($\omega_{\text{cav},0}$), and the zero-detuning crossing angle ($\theta_0$) marking the minimum Rabi splitting ($\Omega_{R,\min}$).
  - **Angle Slider:** Drag to highlight a specific incidence angle on the waterfall stack and track its position on the dispersion plot.
  - **Range Toggle:** Switch between the **Cropped** window ($1900\text{--}2200\text{ cm}^{-1}$) and the **Full FTIR Range**.
  - **Save PNG Button:** Exports a high-resolution PNG snapshot directly into the `output/` folder.

### Lineshape Fit & Residual Diagnostics (`run_fit_check`)
- **Top Row:** Compares a **Gaussian fit** (left) and **Lorentzian fit** (middle) on the bare molecular absorbance peak alongside **Lorentzian fit(s)** (right) on the solvent-only cavity modes over $1900\text{--}2200\text{ cm}^{-1}$.
- **Bottom Row:** Displays the corresponding residual curves ($\text{Data} - \text{Fit}$) and RMSE values directly beneath each spectrum.
- **Navigation & Export:** Scroll to zoom in on any panel, right-click and drag to pan, `Ctrl + Left-Click` to reset zoom, or click **Save PNG** to save to `output/`.

---

## 6. Troubleshooting

- **`'julia' is not recognized...` (Windows) or `command not found: julia` (macOS):** Julia is either not installed yet or was not added to your system PATH. Re-run the Julia installer and restart your computer.
- **Window closes immediately with an error:** Check that `data/` contains at least one bare `Abs` file, one solvent-only cavity `Trans` file, and at least one coupled cavity `Trans` file following the naming format in Section 3 (ensuring the mirror/cavity name sits right before the spacer thickness).
- **Verify with the reference dataset (`data/test_data/`):** If your own dataset fails to load or fit properly, temporarily move your `.csv` files into a backup subfolder inside `data/`, copy the files from `data/test_data/` into `data/`, and run the launcher to confirm the software setup works as expected. Compare your filenames and CSV format against the files in `data/test_data/`.

---

## 7. Clean Uninstall (After Your Internship)

If you want to completely remove Julia and all downloaded packages from your laptop after the internship:

1. **Save your figures & delete the project folder:** Copy any plots you want to keep out of `output/`, then delete the `vsc-ftir-analysis-tutorial` folder.
2. **Remove cached Julia packages (~2–3 GB):**
   - **Windows:** Press `Win + R`, type `%USERPROFILE%`, press **Enter**, and delete the `.julia` folder (and `.juliaup` if present).
   - **macOS:** Open **Terminal** and run:
     ```bash
     rm -rf ~/.julia ~/.juliaup
     ```
3. **Uninstall Julia:**
   - **Windows:** Go to **Settings → Apps → Installed apps**, find **Julia**, and select **Uninstall** (or run `winget uninstall Julialang.Juliaup` in PowerShell).
   - **macOS:** Drag **Julia** from your **Applications** folder to the Trash (or run `brew uninstall --cask julia` if installed via Homebrew).