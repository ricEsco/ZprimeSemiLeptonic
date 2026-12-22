import uproot # type: ignore
import numpy as np
import matplotlib.pyplot as plt # type: ignore
from scipy.stats import norm

def plot_fitdiagnostics_pulls(file_path, f_true):
    # 1. Open the FitDiagnostics ROOT file
    file = uproot.open(file_path)
    
    # Use the signal+background fit tree where your POI 'NoSC_f' floats
    if "tree_fit_sb" in file:
        tree = file["tree_fit_sb"]
    else:
        raise KeyError("Could not find 'tree_fit_sb' in the file. Ensure you ran with -M FitDiagnostics.")
    
    # 2. Extract the custom POI value and error arrays
    # FitDiagnostics does not include the pre-fit row in this tree, so all entries are your actual toys.
    f_fit = tree["NoSC_f"].array(library="np")
    f_err = tree["NoSC_fErr"].array(library="np")
    fit_status = tree["fit_status"].array(library="np")
    
    # 3. Filter for successful fits (Minuit status 0 means fully converged)
    converged_mask = (fit_status == 0) & (f_err > 0)
    f_fit = f_fit[converged_mask]
    f_err = f_err[converged_mask]
    
    total_toys = len(f_fit)
    if total_toys == 0:
        print("Error: No converged fits found in the tree.")
        return

    # 4. Calculate True Pulls
    pulls = (f_fit - f_true) / f_err
    
    # 5. Perform a Gaussian fit on the pulls
    mu_fit, sigma_fit = norm.fit(pulls)
    
    # Calculate statistical uncertainty on mean and sigma from the fit
    mu_err = sigma_fit / np.sqrt(total_toys)
    sigma_err = sigma_fit / np.sqrt(2 * total_toys)
    
    # 6. Plotting
    plt.figure(figsize=(8, 6))
    
    # Histogram of normalized pull densities
    plt.hist(pulls, bins=30, range=(-4, 4), density=True, 
             alpha=0.6, color='lightcoral', edgecolor='black', label='Toys')
    
    # Overlay the fitted Gaussian curve
    x = np.linspace(-4, 4, 200)
    gauss_curve = norm.pdf(x, mu_fit, sigma_fit)
    plt.plot(x, gauss_curve, 'r-', linewidth=2, 
             label=f'Gaussian Fit\n$\mu = {mu_fit:.2f} \pm {mu_err:.2f}$\n$\sigma = {sigma_fit:.2f} \pm {sigma_err:.2f}$')
    
    # Formatting
    plt.title(f'Pull Distribution from FitDiagnostics ($f_{{true}}$ = {f_true})', fontsize=13, pad=15)
    plt.xlabel(r'Pull: $(f_{fit} - f_{true}) / \sigma_{f}$', fontsize=12)
    plt.ylabel('Probability Density', fontsize=12)
    plt.xlim(-4, 4)
    plt.grid(axis='y', linestyle='--', alpha=0.7)
    plt.legend(loc='upper right', fontsize=11)
    
    # Save the output image
    output_name = f"FitDiagnostics_Pull_f_{str(f_true).replace('.', 'p')}.png"
    plt.savefig(output_name, dpi=300, bbox_inches='tight')
    
    print(f"--- FitDiagnostics Analysis ---")
    print(f"Plot saved to: {output_name}")
    print(f"Total converged toys analyzed: {total_toys}")
    print(f"Pull Mean: {mu_fit:.4f} +/- {mu_err:.4f}")
    print(f"Pull Sigma: {sigma_fit:.4f} +/- {sigma_err:.4f}")

if __name__ == "__main__":

    # Iterate over the injected values for convenience
    NoSC_f_values = [-1.0, -0.5, 0.0, 0.5, 1.0]
    for f_true in NoSC_f_values:
        file_path = f"fitDiagnostics.PullStudy_{str(f_true)}.root"
        plot_fitdiagnostics_pulls(file_path, f_true)
