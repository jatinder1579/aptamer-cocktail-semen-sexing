import argparse
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

# ---------------------------
# Helper functions
# ---------------------------

def permutation_test(grpA, grpB, n_perm=10000, seed=42):
    rng = np.random.default_rng(seed)
    observed_diff = np.mean(grpB) - np.mean(grpA)
    combined = np.concatenate([grpA, grpB])
    nA = len(grpA)

    perm_diffs = []
    for _ in range(n_perm):
        rng.shuffle(combined)
        perm_A = combined[:nA]
        perm_B = combined[nA:]
        perm_diffs.append(np.mean(perm_B) - np.mean(perm_A))

    perm_diffs = np.array(perm_diffs)
    p_value = np.mean(np.abs(perm_diffs) >= abs(observed_diff))
    return observed_diff, p_value


def bootstrap_ci(grpA, grpB, n_boot=10000, seed=42, stat="mean_diff"):
    rng = np.random.default_rng(seed)
    boot_stats = []
    nA, nB = len(grpA), len(grpB)

    for _ in range(n_boot):
        sample_A = rng.choice(grpA, nA, replace=True)
        sample_B = rng.choice(grpB, nB, replace=True)

        if stat == "mean_diff":
            boot_stats.append(np.mean(sample_B) - np.mean(sample_A))
        elif stat == "hedges_g":
            boot_stats.append(hedges_g(sample_A, sample_B))

    lower, upper = np.percentile(boot_stats, [2.5, 97.5])
    return np.mean(boot_stats), (lower, upper)


def hedges_g(grpA, grpB):
    nA, nB = len(grpA), len(grpB)
    meanA, meanB = np.mean(grpA), np.mean(grpB)
    sA, sB = np.var(grpA, ddof=1), np.var(grpB, ddof=1)

    s_pooled = np.sqrt(((nA - 1) * sA + (nB - 1) * sB) / (nA + nB - 2))
    d = (meanB - meanA) / s_pooled

    correction = 1 - (3 / (4 * (nA + nB) - 9))
    g = d * correction
    return g


def pooled_sd(grpA, grpB):
    """Compute pooled SD for two groups"""
    nA, nB = len(grpA), len(grpB)
    sA, sB = np.var(grpA, ddof=1), np.var(grpB, ddof=1)
    return np.sqrt(((nA - 1) * sA + (nB - 1) * sB) / (nA + nB - 2))


# ---------------------------
# Main
# ---------------------------

def main():
    parser = argparse.ArgumentParser(description="Permutation + Bootstrap analysis (all sheets -> separate output sheets)")
    parser.add_argument("input_file", type=str, help="Excel file with data (first column must be 'Group')")
    args = parser.parse_args()

    # Load all sheets
    all_sheets = pd.read_excel(args.input_file, sheet_name=None)

    # Create Excel writer to save multiple sheets
    with pd.ExcelWriter("statistical_test_results.xlsx", engine="openpyxl") as writer:
        for sheet_name, df in all_sheets.items():
            variables = [col for col in df.columns if col.lower() != "group"]
            results = []

            for var in variables:
                grpA = df[df["Group"] == "Control"][var].dropna().values
                grpB = df[df["Group"] == "Treatment"][var].dropna().values

                if len(grpA) == 0 or len(grpB) == 0:
                    continue  # skip if missing data

                # Permutation test
                mean_diff, p_perm = permutation_test(grpA, grpB)

                # Bootstrap CI for mean difference
                _, (ci_low, ci_high) = bootstrap_ci(grpA, grpB, stat="mean_diff")

                # Hedges’ g with bootstrap CI
                g_value = hedges_g(grpA, grpB)
                _, (g_low, g_high) = bootstrap_ci(grpA, grpB, stat="hedges_g")

                # Raw and pooled SDs
                sdA = np.std(grpA, ddof=1)
                sdB = np.std(grpB, ddof=1)
                sd_pooled = pooled_sd(grpA, grpB)

                # Standard Errors
                seA = sdA / np.sqrt(len(grpA))
                seB = sdB / np.sqrt(len(grpB))
                se_pooled = sd_pooled / np.sqrt(len(grpA) + len(grpB))

                results.append({
                    "Variable": var,
                    "Control_Mean": np.mean(grpA),
                    "Treatment_Mean": np.mean(grpB),
                    "Control_SD": sdA,
                    "Treatment_SD": sdB,
                    "Pooled_SD": sd_pooled,
                    "Control_SE": seA,
                    "Treatment_SE": seB,
                    "Pooled_SE": se_pooled,
                    "Mean_Difference": mean_diff,
                    "Diff_CI_95": f"[{ci_low:.3f}, {ci_high:.3f}]",
                    "Permutation_p": p_perm,
                    "Hedges_g": g_value,
                    "Hedges_g_CI_95": f"[{g_low:.3f}, {g_high:.3f}]"
                })

            res_df = pd.DataFrame(results)

            # Apply FDR correction within this sheet
            if not res_df.empty:
                pvals = res_df["Permutation_p"].values
                _, pvals_fdr, _, _ = multipletests(pvals, method="fdr_bh")
                res_df["Permutation_p_FDR"] = pvals_fdr

            # Write this sheet to Excel
            res_df.to_excel(writer, sheet_name=sheet_name[:31], index=False)  # Excel sheet name limit = 31 chars

    print("Analysis complete. Results saved to 'statistical_test_results.xlsx'.")


if __name__ == "__main__":
    main()
