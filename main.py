import os
import math
import pandas as pd
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import subprocess
import sys

def install_package(package):
    """
    Install a Python package using pip
    """
    try:
        subprocess.check_call([sys.executable, "-m", "pip", "install", package])
        return True
    except Exception as e:
        print(f"  Failed to install {package}: {e}")
        return False

def load_csv_data(csv_file):
    """
    Load data from CSV file
    
    Parameters:
    - csv_file: path to CSV file
    
    Returns:
    - DataFrame with data
    """
    try:
        df = pd.read_csv(csv_file)
        print(f"    Shape: {df.shape[0]} rows x {df.shape[1]} columns")
        return df
    except Exception as e:
        print(f"    ✗ Error reading CSV: {e}")
        return None

def parse_wide_format_data(df):
    """
    Parse wide format data with repeating triplets (Ppr, Tpr, z)
    
    Parameters:
    - df: DataFrame with wide format data
    
    Returns:
    - Tpr_values: array of unique Tpr values
    - Ppr_data: list of Ppr arrays for each Tpr
    - Z_data: list of Z arrays for each Tpr
    """
    try:
        headers = df.columns.tolist()
        
        Tpr_values = []
        Ppr_data = []
        Z_data = []
        
        # Process columns in groups of 3
        for col_idx in range(0, len(headers), 3):
            try:
                if col_idx + 2 >= len(headers):
                    break
                
                # Get Tpr from the second column of the triplet
                tpr_col_name = headers[col_idx + 1]
                
                # Try to extract Tpr value from column name
                if isinstance(tpr_col_name, (int, float)):
                    tpr_value = float(tpr_col_name)
                elif isinstance(tpr_col_name, str):
                    try:
                        tpr_value = float(tpr_col_name)
                    except ValueError:
                        continue
                else:
                    continue
                
                Tpr_values.append(tpr_value)
                
                # Get Ppr and z columns
                ppr_col = df.iloc[:, col_idx]
                z_col = df.iloc[:, col_idx + 2]
                
                # Remove NaN values
                valid_mask = ~(ppr_col.isna() | z_col.isna())
                ppr_clean = ppr_col[valid_mask].values
                z_clean = z_col[valid_mask].values
                
                if len(ppr_clean) > 0 and len(z_clean) > 0:
                    Ppr_data.append(ppr_clean)
                    Z_data.append(z_clean)
                
            except Exception as e:
                print(f"    Skipping column group {col_idx}: {e}")
                continue
        
        return Tpr_values, Ppr_data, Z_data
        
    except Exception as e:
        print(f"  ✗ Error parsing wide format: {e}")
        return None, None, None

def create_interpolation_grid(Tpr_values, Ppr_data, Z_data):
    """
    Create interpolation grid from parsed data
    
    Parameters:
    - Tpr_values: array of unique Tpr values
    - Ppr_data: list of Ppr arrays for each Tpr
    - Z_data: list of Z arrays for each Tpr
    
    Returns:
    - Z_interpolator: interpolation function
    - all_ppr: unique Ppr values
    - Tpr_values: sorted Tpr values
    """
    try:
        # Get unique Ppr values
        all_ppr = np.unique(np.concatenate(Ppr_data))
        
        # Sort Tpr values
        Tpr_values = np.sort(Tpr_values)
        
        print(f"    Unique Ppr values: {len(all_ppr)}")
        print(f"    Ppr range: {all_ppr[0]:.4f} to {all_ppr[-1]:.4f}")
        print(f"    Unique Tpr values: {len(Tpr_values)}")
        print(f"    Tpr range: {Tpr_values[0]:.2f} to {Tpr_values[-1]:.2f}")
        
        # Create a grid for interpolation
        z_grid = np.zeros((len(all_ppr), len(Tpr_values)))
        
        for j, tpr in enumerate(Tpr_values):
            try:
                # Find which data group corresponds to this Tpr
                for k, ppr_array in enumerate(Ppr_data):
                    if k < len(Tpr_values) and abs(Tpr_values[k] - tpr) < 0.01:
                        # Create interpolation for this Tpr
                        for i, ppr in enumerate(all_ppr):
                            # Find exact match or interpolate
                            idx = np.where(ppr_array == ppr)[0]
                            if len(idx) > 0:
                                z_grid[i, j] = Z_data[k][idx[0]]
                            else:
                                # Interpolate between nearest Ppr values
                                idx_left = np.searchsorted(ppr_array, ppr) - 1
                                idx_right = idx_left + 1
                                
                                if idx_left >= 0 and idx_right < len(ppr_array):
                                    ppr_left = ppr_array[idx_left]
                                    ppr_right = ppr_array[idx_right]
                                    z_left = Z_data[k][idx_left]
                                    z_right = Z_data[k][idx_right]
                                    
                                    # Linear interpolation
                                    z_grid[i, j] = z_left + (z_right - z_left) * (ppr - ppr_left) / (ppr_right - ppr_left)
                                elif idx_left >= 0:
                                    z_grid[i, j] = Z_data[k][idx_left]
                                elif idx_right < len(ppr_array):
                                    z_grid[i, j] = Z_data[k][idx_right]
                                else:
                                    z_grid[i, j] = 1.0
            except Exception as e:
                print(f"    Warning: Error processing Tpr={tpr}: {e}")
                continue
        
        # Create interpolation function
        Z_interpolator = RegularGridInterpolator(
            (all_ppr, Tpr_values),
            z_grid,
            method='linear',
            bounds_error=False,
            fill_value=None
        )
        
        return Z_interpolator, all_ppr, Tpr_values
        
    except Exception as e:
        print(f"  ✗ Error creating interpolation grid: {e}")
        return None, None, None

def load_standing_katz_data():
    """
    Load Standing-Katz compressibility factor data from single merged CSV file
    - SK_data.csv: Complete data (Ppr from 0 to 16+ for all Tpr values)
    
    Returns:
    - Z_interpolator: interpolation function that returns Z for given (Ppr, Tpr)
    - Ppr_values: array of Ppr values
    - Tpr_values: array of Tpr values
    """
    
    try:
        # Get the directory where this Python file is located
        current_dir = os.path.dirname(os.path.abspath(__file__))
        
        # Create path to the Standing_Kats_dataset folder
        dataset_folder = os.path.join(current_dir, 'Standing_Kats_dataset')
        
        print(f"\nLooking for data in: {dataset_folder}")
        
        # Check if the folder exists
        if not os.path.exists(dataset_folder):
            print(f"  ✗ Folder not found: {dataset_folder}")
            print(f"  Creating folder: {dataset_folder}")
            os.makedirs(dataset_folder)
            print(f"  ✓ Folder created. Please place SK_data.csv in this folder.")
            return None, None, None
        
        # Load ONLY the merged CSV file (SK_data.csv)
        csv_file = os.path.join(dataset_folder, 'SK_data.csv')
        
        print(f"\n  Looking for: {csv_file}")
        
        if not os.path.exists(csv_file):
            print(f"  ✗ File not found: {csv_file}")
            print(f"\n  Please ensure SK_data.csv is in: {dataset_folder}")
            return None, None, None
        
        # Load CSV
        df = load_csv_data(csv_file)
        if df is None:
            return None, None, None
        
        # Parse data
        print("  Parsing data...")
        Tpr_values, Ppr_data, Z_data = parse_wide_format_data(df)
        
        if Tpr_values is None:
            print("  ✗ Failed to parse data")
            return None, None, None
        
        print(f"  ✓ Data loaded: {len(Tpr_values)} Tpr values")
        print(f"    Tpr range: {min(Tpr_values):.2f} to {max(Tpr_values):.2f}")
        
        # Create interpolation grid
        print("\n  Creating interpolation grid...")
        Z_interpolator, Ppr_values, Tpr_values = create_interpolation_grid(
            Tpr_values, Ppr_data, Z_data
        )
        
        if Z_interpolator is None:
            return None, None, None
        
        print("\n  ✓ Standing-Katz database loaded successfully!")
        print(f"    Total Ppr range: {Ppr_values[0]:.4f} to {Ppr_values[-1]:.4f}")
        print(f"    Total Tpr range: {Tpr_values[0]:.2f} to {Tpr_values[-1]:.2f}")
        
        return Z_interpolator, Ppr_values, Tpr_values
        
    except Exception as e:
        print(f"  ✗ Error loading Standing-Katz data: {e}")
        return None, None, None
    
def calculate_pseudo_critical_properties(gamma_g):
    """
    Calculate pseudo-critical properties using Standing correlation
    
    Parameters:
    - gamma_g: gas specific gravity
    
    Returns:
    - T_pc: pseudo-critical temperature (°R)
    - P_pc: pseudo-critical pressure (psia)
    """
    try:
        # Standing correlation (1941)
        T_pc = 168 + 325 * gamma_g - 12.5 * gamma_g**2  # °R
        P_pc = 677 + 15.0 * gamma_g - 37.5 * gamma_g**2  # psia
        return T_pc, P_pc
    except Exception as e:
        print(f"  Error calculating pseudo-critical properties: {e}")
        return 400, 600  # Return default values

def round_tpr_to_005(T_pr):
    """
    Round Tpr to nearest 0.05
    
    Parameters:
    - T_pr: pseudo-reduced temperature
    
    Returns:
    - rounded Tpr value
    """
    try:
        return round(T_pr * 20) / 20
    except Exception as e:
        print(f"  Error rounding Tpr: {e}")
        return T_pr

def get_z_from_chart(P_pr, T_pr, Z_interpolator, Ppr_values, Tpr_values):
    """
    Get Z factor directly from Standing-Katz chart using interpolation
    
    Parameters:
    - P_pr: pseudo-reduced pressure
    - T_pr: pseudo-reduced temperature
    - Z_interpolator: interpolation function
    - Ppr_values: array of Ppr values from dataset
    - Tpr_values: array of Tpr values from dataset
    
    Returns:
    - Z factor from chart
    """
    try:
        # Round Tpr to nearest 0.05 for chart lookup
        T_pr_rounded = round_tpr_to_005(T_pr)
        
        if Z_interpolator is not None:
            # Check if T_pr_rounded is within bounds
            if T_pr_rounded < Tpr_values[0]:
                T_pr_rounded = Tpr_values[0]
                print(f"    Note: T_pr={T_pr:.4f} below chart range, using T_pr={T_pr_rounded:.2f}")
            elif T_pr_rounded > Tpr_values[-1]:
                T_pr_rounded = Tpr_values[-1]
                print(f"    Note: T_pr={T_pr:.4f} above chart range, using T_pr={T_pr_rounded:.2f}")
            
            # Clip P_pr to bounds
            P_pr_clipped = max(Ppr_values[0], min(P_pr, Ppr_values[-1]))
            
            # Get Z from interpolation
            Z = float(Z_interpolator([[P_pr_clipped, T_pr_rounded]])[0])
            
            # Ensure Z is within physical range
            Z = max(0.5, min(1.5, Z))
            
            return Z, T_pr_rounded
        else:
            print("    Warning: No interpolation function available, using Z=1.0")
            return 1.0, T_pr_rounded
        
    except Exception as e:
        print(f"    Error getting Z from chart: {e}, using Z=1.0")
        return 1.0, T_pr

def solve_pwb(Ph, h, T_avg, gamma_g, Z_interpolator, Ppr_values, Tpr_values, 
              epsilon=1e-6, max_iterations=100):
    """
    Solve for bottomhole pressure (P_wb) using iterative method
    Based on the equation: P_wb = P_wh * exp[0.01875 * gamma_g * h / (Z * T)]
    
    Note: The equation uses Z directly (not Sigma = 1/Z)
    
    Parameters:
    - Ph: wellhead pressure P_wh (psia)
    - h: depth or height difference (ft)
    - T_avg: average temperature (°R = °F + 460)
    - gamma_g: gas specific gravity
    - Z_interpolator: interpolation function for Z factors from chart
    - Ppr_values, Tpr_values: dataset arrays
    - epsilon: convergence tolerance
    - max_iterations: maximum number of iterations
    
    Returns:
    - P_wb: calculated bottomhole pressure (psia)
    - iterations: number of iterations performed
    - error: final relative error
    - Z_final: final Z-factor from chart
    - P_pr_final: final pseudo-reduced pressure
    - T_pr_final: final pseudo-reduced temperature
    """
    try:
        print("\n" + "=" * 90)
        print("STANDING-KATZ Z-FACTOR CHART LOOKUP")
        print("=" * 90)
        print(f"\nInput Parameters:")
        print(f"  Wellhead Pressure (P_wh) = {Ph:>10.2f} psia")
        print(f"  Depth (h)                = {h:>10.2f} ft")
        print(f"  Average Temperature      = {T_avg:>10.2f} °R ({T_avg-460:.1f} °F)")
        print(f"  Gas Specific Gravity (γ_g)= {gamma_g:>10.3f}")
        print(f"  Convergence Tolerance    = {epsilon:>10.2e}")
        print("\n" + "-" * 90)
        
        # Calculate pseudo-critical properties
        T_pc, P_pc = calculate_pseudo_critical_properties(gamma_g)
        
        print(f"\nPseudo-Critical Properties (Standing Correlation):")
        print(f"  T_pc = {T_pc:.2f} °R")
        print(f"  P_pc = {P_pc:.2f} psia")
        
        # Initial T_pr for wellhead conditions
        T_pr_wh = T_avg / T_pc
        T_pr_rounded = round_tpr_to_005(T_pr_wh)
        print(f"  T_pr (wellhead) = {T_pr_wh:.4f} → rounded to {T_pr_rounded:.2f}")
        
        # Step 1: Initial guess using simplified equation (assuming Z = 1)
        P_wb_initial = Ph * math.exp((0.01875 * gamma_g * h) / T_avg)
        P_wb = P_wb_initial
        
        print(f"\nInitial Guess (assuming Z=1): P_wb = {P_wb_initial:.2f} psia")
        print("\n" + "-" * 90)
        print(f"{'Iter':<6} {'P_avg (psia)':<14} {'P_pr':<10} {'T_pr':<10} {'Z from Chart':<13} {'P_wb (psia)':<14} {'Error':<12}")
        print("-" * 90)
        
        # Iterative calculation
        Z_from_chart = 1.0
        P_pr = 0
        T_pr_rounded = 0
        
        for iteration in range(max_iterations):
            try:
                # Step 2: Calculate average pressure
                P_avg = (P_wb + Ph) / 2
                
                # Step 3: Calculate pseudo-reduced properties at average pressure
                T_pr = T_avg / T_pc
                P_pr = P_avg / P_pc
                
                # Step 4: Get Z from Standing-Katz chart based on P_pr and T_pr
                Z_from_chart, T_pr_rounded = get_z_from_chart(
                    P_pr, T_pr, Z_interpolator, Ppr_values, Tpr_values
                )
                
                # Step 5: Calculate new P_wb using Z from chart
                # Using the equation: P_wb = P_wh * exp(0.01875 * gamma_g * h / (Z * T))
                exponent = (0.01875 * gamma_g * h) / (Z_from_chart * T_avg)
                P_wb_new = Ph * math.exp(exponent)
                
                # Step 6: Calculate relative error
                error = abs((P_wb_new - P_wb) / P_wb)
                
                # Print iteration details
                print(f"{iteration+1:<6} {P_avg:<14.2f} {P_pr:<10.4f} {T_pr_rounded:<10.2f} "
                      f"{Z_from_chart:<13.4f} {P_wb_new:<14.2f} {error:<12.2e}")
                
                # Check convergence
                if error < epsilon:
                    print("-" * 90)
                    print(f"\n✓ CONVERGED after {iteration + 1} iterations")
                    print(f"  Final relative error = {error:.2e} (< {epsilon:.2e})")
                    return P_wb_new, iteration + 1, error, Z_from_chart, P_pr, T_pr_rounded
                
                # Update P_wb for next iteration
                P_wb = P_wb_new
                
                # Safety check to prevent unrealistic values
                if P_wb > 20000 or P_wb < Ph:
                    print(f"\n⚠ Warning: P_wb = {P_wb:.2f} psia is unrealistic")
                    break
                    
            except Exception as e:
                print(f"  Error in iteration {iteration + 1}: {e}")
                break
        
        print("-" * 90)
        print(f"\n⚠ Maximum iterations ({max_iterations}) reached without convergence")
        return P_wb, max_iterations, error, Z_from_chart, P_pr, T_pr_rounded
        
    except Exception as e:
        print(f"  Error in solve_pwb: {e}")
        return Ph, 0, 1.0, 1.0, 0, 0

def get_user_input():
    """
    Get input values from the user with validation
    """
    try:
        print("\n" + "=" * 90)
        print("ENTER WELL PARAMETERS")
        print("=" * 90)
        
        # Get wellhead pressure
        while True:
            try:
                Ph = float(input("\nEnter Wellhead Pressure P_wh (psia): "))
                if Ph <= 0:
                    print("  Error: Pressure must be positive. Please try again.")
                    continue
                break
            except ValueError:
                print("  Error: Invalid input. Please enter a number.")
        
        # Get depth
        while True:
            try:
                h = float(input("Enter Depth/Height h (ft): "))
                if h <= 0:
                    print("  Error: Depth must be positive. Please try again.")
                    continue
                break
            except ValueError:
                print("  Error: Invalid input. Please enter a number.")
        
        # Get temperature
        while True:
            try:
                T_F = float(input("Enter Average Temperature (°F): "))
                T_avg = T_F + 460  # Convert to Rankine
                if T_avg <= 460:
                    print("  Error: Temperature must be above absolute zero. Please try again.")
                    continue
                print(f"  → Temperature in Rankine: {T_avg:.2f} °R")
                break
            except ValueError:
                print("  Error: Invalid input. Please enter a number.")
        
        # Get gas specific gravity
        while True:
            try:
                gamma_g = float(input("Enter Gas Specific Gravity (γ_g, typically 0.6-0.8): "))
                if gamma_g <= 0:
                    print("  Error: Specific gravity must be positive. Please try again.")
                    continue
                if gamma_g > 2.0:
                    print("  Warning: Gas gravity > 2.0 is unusual. Continue anyway? (y/n): ", end="")
                    confirm = input().lower()
                    if confirm != 'y':
                        continue
                break
            except ValueError:
                print("  Error: Invalid input. Please enter a number.")
        
        # Get convergence tolerance (optional)
        print("\nConvergence Tolerance (default = 1e-6):")
        epsilon_input = input("Press Enter for default or enter custom value: ")
        if epsilon_input.strip() == "":
            epsilon = 1e-6
        else:
            try:
                epsilon = float(epsilon_input)
                if epsilon <= 0:
                    print("  Using default tolerance (1e-6)")
                    epsilon = 1e-6
            except ValueError:
                print("  Invalid input. Using default tolerance (1e-6)")
                epsilon = 1e-6
        
        # Get max iterations (optional)
        print("\nMaximum Iterations (default = 50):")
        max_iter_input = input("Press Enter for default or enter custom value: ")
        if max_iter_input.strip() == "":
            max_iterations = 50
        else:
            try:
                max_iterations = int(max_iter_input)
                if max_iterations <= 0:
                    print("  Using default (50 iterations)")
                    max_iterations = 50
            except ValueError:
                print("  Invalid input. Using default (50 iterations)")
                max_iterations = 50
        
        return Ph, h, T_avg, gamma_g, epsilon, max_iterations
        
    except Exception as e:
        print(f"  Error getting user input: {e}")
        return 500, 5000, 640, 0.65, 1e-6, 50

def display_results(Ph, h, T_avg, gamma_g, P_wb_final, iterations, final_error, 
                   Z_final, P_pr_final, T_pr_final, initial_guess):
    """
    Display final calculation results
    """
    print("\n" + "=" * 90)
    print("FINAL RESULTS")
    print("=" * 90)
    print(f"\n  Wellhead Pressure (P_wh)        = {Ph:>10.2f} psia")
    print(f"  Bottomhole Pressure (P_wb)      = {P_wb_final:>10.2f} psia")
    print(f"  Pressure Difference             = {P_wb_final - Ph:>10.2f} psia")
    print(f"  Pressure Ratio (P_wb/P_wh)      = {P_wb_final/Ph:>10.4f}")
    print(f"\n  Number of iterations            = {iterations}")
    print(f"  Final relative error            = {final_error:.2e}")
    
    # Calculate final pseudo-reduced properties
    T_pc, P_pc = calculate_pseudo_critical_properties(gamma_g)
    P_avg_final = (P_wb_final + Ph) / 2
    P_pr_avg = P_avg_final / P_pc
    T_pr_avg = T_avg / T_pc
    
    print(f"\nFinal Pseudo-Reduced Properties:")
    print(f"  P_pr (avg) = {P_pr_avg:.4f}")
    print(f"  T_pr (avg) = {T_pr_avg:.4f} → rounded to {round_tpr_to_005(T_pr_avg):.2f}")
    print(f"  Z-factor (from Standing-Katz chart) = {Z_final:.4f}")
    
    print(f"\nComparison with Initial Guess (Z=1):")
    print(f"  Initial guess: {initial_guess:.2f} psia")
    print(f"  Final result:  {P_wb_final:.2f} psia")
    print(f"  Difference:    {abs(P_wb_final - initial_guess):.2f} psia")
    print(f"  Correction:    {(P_wb_final/initial_guess - 1)*100:.2f}%")
    
    print("\n" + "=" * 90)

def main():
    """
    Main function to run the calculation
    """
    try:
        print("\n" + "=" * 90)
        print("STANDING-KATZ BOTTOMHOLE PRESSURE CALCULATOR")
        print("Using Z-Factor Chart from CSV Data: SK_data.csv and HighP.csv")
        print("=" * 90)
        
        # FIRST: Load Standing-Katz data from CSV files
        print("\n[STEP 1] Loading Standing-Katz Z-Factor Chart from CSV...")
        Z_interpolator, Ppr_values, Tpr_values = load_standing_katz_data()
        
        if Z_interpolator is None:
            print("\n⚠ FATAL ERROR: Could not load CSV data. Please check file format.")
            print("\nRequired files in 'Standing_Kats_dataset' folder:")
            print("  1. SK_data.csv - Low pressure data (Ppr 0-15)")
            print("  2. HighP.csv - High pressure data (Ppr > 15) [Optional]")
            print("\nExpected CSV format (wide format with repeating triplets):")
            print("  Column 1: Ppr    Column 2: Tpr (e.g., 1.05)    Column 3: z")
            print("  Column 4: Ppr    Column 5: Tpr (e.g., 1.10)    Column 6: z")
            print("  ... and so on for each Tpr value")
            input("\nPress Enter to exit...")
            return
        
        # SECOND: Ask for user input
        print("\n[STEP 2] Enter Well Parameters")
        Ph, h, T_avg, gamma_g, epsilon, max_iterations = get_user_input()
        
        # THIRD: Run the iterative solution
        print("\n[STEP 3] Calculating Bottomhole Pressure using Z-Factor Chart...")
        P_wb_final, iterations, final_error, Z_final, P_pr_final, T_pr_final = solve_pwb(
            Ph=Ph,
            h=h,
            T_avg=T_avg,
            gamma_g=gamma_g,
            Z_interpolator=Z_interpolator,
            Ppr_values=Ppr_values,
            Tpr_values=Tpr_values,
            epsilon=epsilon,
            max_iterations=max_iterations
        )
        
        # Calculate initial guess for comparison
        initial_guess = Ph * math.exp((0.01875 * gamma_g * h) / T_avg)
        
        # Display final results
        display_results(Ph, h, T_avg, gamma_g, P_wb_final, iterations, final_error, 
                       Z_final, P_pr_final, T_pr_final, initial_guess)
        
        # Ask if user wants to run another calculation
        print("\nRun another calculation? (y/n): ", end="")
        another = input().lower()
        if another == 'y':
            main()
        else:
            print("\nThank you for using the Bottomhole Pressure Calculator!")
            
    except KeyboardInterrupt:
        print("\n\nProgram interrupted by user. Goodbye!")
    except Exception as e:
        print(f"\nUnexpected error in main: {e}")
        print("Please restart the program.")
        input("\nPress Enter to exit...")

# Check for required packages at startup
try:
    import pandas
    import scipy
except ImportError:
    print("\n" + "=" * 90)
    print("INSTALLING REQUIRED PACKAGES")
    print("=" * 90)
    print("\nThis program requires: pandas, scipy, numpy")
    print("Installing now...")
    
    try:
        subprocess.check_call([sys.executable, "-m", "pip", "install", "pandas", "scipy", "numpy"])
        print("\nPackages installed successfully! Please run the program again.")
    except Exception as e:
        print(f"\nFailed to install packages: {e}")
        print("Please install manually using: pip install pandas scipy numpy")
    
    input("\nPress Enter to exit...")
    exit()

# Run the program
if __name__ == "__main__":
    main()