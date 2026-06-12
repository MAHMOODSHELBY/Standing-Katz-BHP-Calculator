# Standing-Katz Reservoir Gas Bottomhole Pressure (BHP) Calculator

An advanced, engineering-grade computational tool written in Python to calculate the bottomhole flowing pressure ($P_{wb}$) of gas wells by dynamically incorporating the pressure-dependent gas deviation factor ($Z$-factor). 

The tool uses Scipy's high-fidelity 2D interpolation algorithms to query digitized Standing-Katz chart data (`SK_data.csv`) and employs the Standing correlations (1941) to predict gas pseudo-critical properties. It implements an iterative mathematical solver to compute BHP under varying well conditions.

---

## 📖 Theoretical Background & Engineering Formulation

In petroleum engineering, predicting the bottomhole pressure of a gas well requires accounting for the hydrostatic weight of the gas column. Since gas density changes with pressure and temperature, the gas deviation factor ($Z$-factor) varies along the flow path. This program solves the pressure profile iteratively using the **Average Temperature and Pressure Method**.

### 1. Pseudo-Critical Properties (Standing Correlation, 1941)
The pseudo-critical temperature ($T_{pc}$) and pressure ($P_{pc}$) of the natural gas mixture are estimated from the gas specific gravity ($\gamma_g$) using Standing's correlations:

$$T_{pc} = 168 + 325\gamma_g - 12.5\gamma_g^2 \quad [^\circ\text{R}]$$

$$P_{pc} = 677 + 15.0\gamma_g - 37.5\gamma_g^2 \quad [\text{psia}]$$

### 2. Pseudo-Reduced Conditions
At any point, the pseudo-reduced temperature ($T_{pr}$) and pressure ($P_{pr}$) are defined as:

$$T_{pr} = \frac{T_{\text{avg}}}{T_{pc}}$$

$$P_{pr} = \frac{P_{\text{avg}}}{P_{pc}}$$

*Note: In alignment with classic Standing-Katz chart profiles, $T_{pr}$ is rounded to the nearest $0.05$ to query the respective isotherm curves.*

### 3. Iterative Bottomhole Pressure Governing Equation
The bottomhole pressure ($P_{wb}$) is solved using the integrated hydrostatic gas column equation:

$$P_{wb} = P_{wh} \cdot \exp\left( \frac{0.01875 \cdot \gamma_g \cdot h}{Z_{\text{avg}} \cdot T_{\text{avg}}} \right)$$

Where:
* $P_{wh}$ = Wellhead flowing pressure ($\text{psia}$)
* $P_{wb}$ = Bottomhole flowing pressure ($\text{psia}$)
* $h$ = True vertical depth of the well ($\text{ft}$)
* $\gamma_g$ = Gas specific gravity ($\text{air} = 1.0$)
* $T_{\text{avg}}$ = Average wellbore temperature ($^\circ\text{R} = ^\circ\text{F} + 460$)
* $Z_{\text{avg}}$ = Gas deviation factor evaluated at average conditions $P_{\text{avg}} = \frac{P_{wb} + P_{wh}}{2}$ and $T_{\text{avg}}$

### 4. Convergence Algorithm
Since $Z_{\text{avg}}$ depends on $P_{wb}$ (via $P_{\text{avg}}$), and $P_{wb}$ depends on $Z_{\text{avg}}$, the system is solved iteratively:
1. **Initial Guess**: Set $Z_{\text{avg}} = 1.0$ and calculate an initial $P_{wb}^{(0)}$.
2. **Iteration Step**:
   * Compute average pressure: $P_{\text{avg}}^{(k)} = \frac{P_{wb}^{(k)} + P_{wh}}{2}$
   * Determine pseudo-reduced pressure $P_{pr}^{(k)}$ and temperature $T_{pr}$.
   * Query the Standing-Katz database using 2D bilinear interpolation to extract the corresponding $Z$-factor $Z_{\text{avg}}^{(k)}$.
   * Compute the updated bottomhole pressure $P_{wb}^{(k+1)}$.
3. **Convergence Check**: Compute the relative error:
   $$\text{Error} = \left| \frac{P_{wb}^{(k+1)} - P_{wb}^{(k)}}{P_{wb}^{(k)}} \right|$$
   Repeat until $\text{Error} < \epsilon$ (default tolerance $\epsilon = 10^{-6}$) or maximum iterations are reached.

---

## ⚡ Key Features

* **High-Fidelity 2D Interpolation**: Utilizes `scipy.interpolate.RegularGridInterpolator` to construct a smooth, robust $Z$-factor lookup engine across the entire Standing-Katz chart envelope.
* **Smart Triplet CSV Parsing**: Programmatically reads wide-format CSVs with repeating $(P_{pr}, T_{pr}, Z)$ columns, filters out invalid/NaN entries, and dynamically builds a uniform grid.
* **Interactive Engineering Console**: Prompt-driven command line interface with full validation of physical bounds (e.g., negative pressures/depths, temperatures near absolute zero).
* **Verbose Iteration Auditing**: Displays a detailed step-by-step table showing the convergence path, average pressures, pseudo-reduced properties, interpolated $Z$-factors, and relative errors.
* **Auto-Bootstrapping Environment**: Automatically detects, alerts, and installs missing dependencies (`pandas`, `numpy`, `scipy`) if run in an unconfigured environment.

---

## 📁 Repository Structure

```filepath
Reservoir_Fluids_Project/
├── Standing_Kats_dataset/
│   └── SK_data.csv          # Merged Standing-Katz z-factor dataset
├── main.py                  # Main interactive Python script and solver engine
├── requirements.txt         # Core and development dependencies
└── README.md                # Project documentation
```

---

## 🛠️ Installation & Setup

### Prerequisites
* Python 3.8 or higher is recommended.

### 1. Clone the Repository
```bash
git clone https://github.com/yourusername/Reservoir_Fluids_Project.git
cd Reservoir_Fluids_Project
```

### 2. Configure Virtual Environment (Recommended)
```bash
# Create virtual environment
python -m venv venv

# Activate virtual environment
# On Linux/macOS:
source venv/bin/activate
# On Windows:
venv\Scripts\activate
```

### 3. Install Dependencies
```bash
pip install -r requirements.txt
```

---

## 🚀 How to Run

Execute the main calculation script using Python:

```bash
python main.py
```

### Example Input Session
Upon launching, the interactive CLI will guide you through entering parameters:

```text
==========================================================================================
STANDING-KATZ BOTTOMHOLE PRESSURE CALCULATOR
Using Z-Factor Chart from CSV Data: SK_data.csv and HighP.csv
==========================================================================================

[STEP 1] Loading Standing-Katz Z-Factor Chart from CSV...

Looking for data in: /path/to/Reservoir_Fluids_Project/Standing_Kats_dataset

  Looking for: /path/to/Reservoir_Fluids_Project/Standing_Kats_dataset/SK_data.csv
    Shape: 2966 rows x 60 columns
  Parsing data...
  ✓ Data loaded: 20 Tpr values
    Tpr range: 1.05 to 3.00

  Creating interpolation grid...
    Unique Ppr values: 2966
    Ppr range: 0.0000 to 15.0000
    Unique Tpr values: 20
    Tpr range: 1.05 to 3.00

  ✓ Standing-Katz database loaded successfully!
    Total Ppr range: 0.0000 to 15.0000
    Total Tpr range: 1.05 to 3.00

[STEP 2] Enter Well Parameters

==========================================================================================
ENTER WELL PARAMETERS
==========================================================================================

Enter Wellhead Pressure P_wh (psia): 2000
Enter Depth/Height h (ft): 10000
Enter Average Temperature (°F): 150
  → Temperature in Rankine: 610.00 °R
Enter Gas Specific Gravity (γ_g, typically 0.6-0.8): 0.65

Convergence Tolerance (default = 1e-6):
Press Enter for default or enter custom value: 

Maximum Iterations (default = 50):
Press Enter for default or enter custom value: 
```

### Example Calculation & Output Log
The system then executes the iterative loop and displays both convergence and comparison metrics:

```text
[STEP 3] Calculating Bottomhole Pressure using Z-Factor Chart...

==========================================================================================
STANDING-KATZ Z-FACTOR CHART LOOKUP
==========================================================================================

Input Parameters:
  Wellhead Pressure (P_wh) =    2000.00 psia
  Depth (h)                =   10000.00 ft
  Average Temperature      =     610.00 °R (150.0f °F)
  Gas Specific Gravity (γ_g)=      0.650
  Convergence Tolerance    =   1.00e-06

------------------------------------------------------------------------------------------

Pseudo-Critical Properties (Standing Correlation):
  T_pc = 374.03 °R
  P_pc = 670.91 psia
  T_pr (wellhead) = 1.6309 → rounded to 1.65

Initial Guess (assuming Z=1): P_wb = 2441.13 psia

------------------------------------------------------------------------------------------
Iter   P_avg (psia)   P_pr       T_pr       Z from Chart  P_wb (psia)    Error       
------------------------------------------------------------------------------------------
1      2220.57        3.3098     1.65       0.8282        2555.26        4.67e-02
2      2277.63        3.3948     1.65       0.8256        2559.07        1.49e-03
3      2279.53        3.3977     1.65       0.8255        2559.20        4.96e-05
4      2279.60        3.3978     1.65       0.8255        2559.20        1.65e-06
5      2279.60        3.3978     1.65       0.8255        2559.20        5.51e-08
------------------------------------------------------------------------------------------

✓ CONVERGED after 5 iterations
  Final relative error = 5.51e-08 (< 1.00e-06)

==========================================================================================
FINAL RESULTS
==========================================================================================

  Wellhead Pressure (P_wh)        =    2000.00 psia
  Bottomhole Pressure (P_wb)      =    2559.20 psia
  Pressure Difference             =     559.20 psia
  Pressure Ratio (P_wb/P_wh)      =     1.2796

  Number of iterations            = 5
  Final relative error            = 5.51e-08

Final Pseudo-Reduced Properties:
  P_pr (avg) = 3.3978
  T_pr (avg) = 1.6309 → rounded to 1.65
  Z-factor (from Standing-Katz chart) = 0.8255

Comparison with Initial Guess (Z=1):
  Initial guess: 2441.13 psia
  Final result:  2559.20 psia
  Difference:    118.07 psia
  Correction:    4.84%

==========================================================================================
```

---

## 📈 CSV Dataset Specifications

The dataset file `Standing_Kats_dataset/SK_data.csv` is structured in a repeating columnar triplet format representing discrete curves of constant pseudo-reduced temperatures ($T_{pr}$):

$$\text{Columns}: [P_{pr}^{(1)}, T_{pr}^{(1)}, Z^{(1)}, P_{pr}^{(2)}, T_{pr}^{(2)}, Z^{(2)}, \dots, P_{pr}^{(n)}, T_{pr}^{(n)}, Z^{(n)}]$$

* Each triplet represents one $T_{pr}$ isotherm (e.g., $1.05, 1.10, \dots, 3.00$).
* Rows containing missing values (where $P_{pr}$ ranges differ between isotherms) are filled with `NaN` and are programmatically filtered during parsing to preserve data integrity.

---

## ⚖️ License & Acknowledgements

This project is intended for educational and professional reservoir engineering calculations. The digitized Standing-Katz chart data is based on the classical publication:
> *Standing, M.B. and Katz, D.L.: "Density of Natural Gases," Trans. AIME (1942) 146, 140-149.*

All core engineering equations are implemented in accordance with standard industry practices.
