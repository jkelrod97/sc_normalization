# Set working directory
os.chdir("/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization/PNAS_code_data")   
# Import KL_regret_new
from KL_regret_new import *
# This package reads RDS files into python
from rds2py import read_rds
import scipy as sp
import numpy as np

# Read in "ground truth"
rna_515_6 = read_rds("../data/rna_515_6.RDS")
rna_515_6_mat = rna_515_6.matrix.tocsc()[:, :200]

# Read in downsampled matrix
rna_515_6_down = read_rds("../data/downsampled_mat_0.25.RDS")
rna_515_6_down_mat = rna_515_6_down.matrix.tocsc()

# Get dimensions
n_rows, n_cols = rna_515_6_down_mat.shape

# Number of estimators
n_estimators = 4

# Array to store KL
kl_array = np.empty((n_estimators, n_cols))

# Array to store estimates
estimate_array = np.empty((n_estimators, n_rows, n_cols))

# Loop over cells
for j in range(n_cols):
    # Extract current cell
    col = rna_515_6_down_mat[:, j].toarray().ravel()
    # Get GT modified estimate
    GT_modified_est = estimate_GT_modified(col)
    # Get GT smoothed estimate
    GT_smoothed_est = estimate_GT_smoothed(col)
    # Get Laplace estimate
    laplace_est = estimate_addc(col, 1)
    # Get NPMLE esimate
    npmle_est = estimate_NPMLE(col.astype(np.int64))[0]

    # Store estimates
    estimate_array[0, :, j] = GT_modified_est
    estimate_array[1, :, j] = GT_smoothed_est
    estimate_array[2, :, j] = laplace_est
    estimate_array[3, :, j] = npmle_est

    # Get "real" counts
    true_col = rna_515_6_mat[:, j].toarray().ravel()
    # Get "real" proportions
    true_prop = true_col / np.sum(true_col)

    # Store KL divergetnce in array
    kl_array[0, j] = KL_div(true_prop, GT_modified_est)
    kl_array[1, j] = KL_div(true_prop, GT_smoothed_est)
    kl_array[2, j] = KL_div(true_prop, laplace_est)
    kl_array[3, j] = KL_div(true_prop, npmle_est)

# Plot it
import matplotlib.pyplot as plt

estimator_names = ['GT modified', 'GT smoothed', 'Laplace', 'NPMLE']  # adjust to match your rows

fig, ax = plt.subplots(figsize=(8, 5))
ax.boxplot(kl_array.T, tick_labels=estimator_names)
ax.set_xlabel('Estimator')
ax.set_ylabel('KL divergence')
ax.set_title('KL divergence by estimator')
plt.show()