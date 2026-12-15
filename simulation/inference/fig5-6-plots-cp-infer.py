
################################################
#
# Plots for Core-Periphery inference
# varying number of nodes
#
################################################

import matplotlib.pyplot as plt
import numpy as np

alpha_value = 0.6

# Plot 1 - for varying CP density ratio

# Data for the plots
x = np.array([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
# Binary
y1_1 = np.array([0.078, 0.117, 0.135, 0.265, 0.378, 0.523, 0.618])
y2_1 = np.array([0.069, 0.094, 0.135, 0.274, 0.408, 0.569, 0.657])
y3_1 = np.array([0.078, 0.093, 0.116, 0.266, 0.449, 0.646, 0.726])
# 0-inflated Poisson
y1_2 = np.array([0.000, 0.052, 0.159, 0.514, 0.885, 0.994, 0.998])
y2_2 = np.array([0.000, 0.028, 0.142, 0.462, 0.801, 0.971, 0.994])
y3_2 = np.array([0.000, 0.072, 0.070, 0.205, 0.458, 0.657, 0.820])
# Beta
y1_3 = np.array([0.068, 0.064, 0.143, 0.281, 0.440, 0.556, 0.664])
y2_3 = np.array([0.046, 0.061, 0.103, 0.226, 0.359, 0.513, 0.614])
y3_3 = np.array([0.046, 0.068, 0.101, 0.171, 0.255, 0.404, 0.563])


# Create a figure and two subplots
fig, axes = plt.subplots(1, 3, figsize=(14, 4))  # 1 row, 3 columns

# First plot: Binary
axes[0].set_xlim(-0.026, 0.326)
axes[0].set_ylim(-0.04, 1.04)
axes[0].set_xlabel('Density Difference Ratio', fontsize=15)
axes[0].set_ylabel('Rejection Proportion', fontsize=15)
axes[0].set_title('Binary', fontsize=15)

axes[0].plot([xi - 0.01 for xi in x], y1_1, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[0].scatter([xi - 0.01 for xi in x], y1_1, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[0].plot(x, y2_1, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[0].scatter(x, y2_1, color='purple', s=40, marker='o', alpha=alpha_value)

axes[0].plot([xi + 0.01 for xi in x], y3_1, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[0].scatter([xi + 0.01 for xi in x], y3_1, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[0].axhline(y=0.1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
axes[0].legend(loc='upper left', fontsize=15)
axes[0].tick_params(axis='y', labelsize=14)
axes[0].set_xticks([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
axes[0].tick_params(axis='x', labelsize=14)

# Add the vertical gray line at x=0.35
axes[0].axvline(x=0.035, color='gray', linestyle='-', linewidth=1.5, alpha=0.3)
# Add the "null" and "non-null" labels
axes[0].text(0.031, 0.35, 'null', verticalalignment='center', horizontalalignment='right', fontsize=12, color='gray')
axes[0].text(0.039, 0.35, 'non-null', verticalalignment='center', horizontalalignment='left', fontsize=12, color='gray')

# Second plot: 0-inflated Poisson
axes[1].set_xlim(-0.026, 0.326)
axes[1].set_ylim(-0.04, 1.04)
axes[1].set_xlabel('Density Difference Ratio', fontsize=15)
axes[1].set_ylabel('Rejection Proportion', fontsize=15)
axes[1].set_title('Zero-inflated Poisson', fontsize=15)

axes[1].plot([xi - 0.01 for xi in x], y1_2, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[1].scatter([xi - 0.01 for xi in x], y1_2, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[1].plot(x, y2_2, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[1].scatter(x, y2_2, color='purple', s=40, marker='o', alpha=alpha_value)

axes[1].plot([xi + 0.01 for xi in x], y3_2, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[1].scatter([xi + 0.01 for xi in x], y3_2, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[1].axhline(y=0.1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
# axes[1].legend(loc='upper left', fontsize=12)
axes[1].tick_params(axis='y', labelsize=14)
axes[1].set_xticks([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
axes[1].tick_params(axis='x', labelsize=14)

# Add the vertical gray line at x=0.35
axes[1].axvline(x=0.035, color='gray', linestyle='-', linewidth=1.5, alpha=0.3)
# Add the "null" and "non-null" labels
axes[1].text(0.031, 0.35, 'null', verticalalignment='center', horizontalalignment='right', fontsize=12, color='gray')
axes[1].text(0.039, 0.35, 'non-null', verticalalignment='center', horizontalalignment='left', fontsize=12, color='gray')


# Third plot: Beta
axes[2].set_xlim(-0.026, 0.326)
axes[2].set_ylim(-0.04, 1.04)
axes[2].set_xlabel('Density Difference Ratio', fontsize=15)
axes[2].set_ylabel('Rejection Proportion', fontsize=15)
axes[2].set_title('Beta', fontsize=15)

axes[2].plot([xi - 0.01 for xi in x], y1_3, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[2].scatter([xi - 0.01 for xi in x], y1_3, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[2].plot(x, y2_3, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[2].scatter(x, y2_3, color='purple', s=40, marker='o', alpha=alpha_value)

axes[2].plot([xi + 0.01 for xi in x], y3_3, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[2].scatter([xi + 0.01 for xi in x], y3_3, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[2].axhline(y=0.1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
# axes[2].legend(loc='upper left', fontsize=12)
axes[2].tick_params(axis='y', labelsize=14)
axes[2].set_xticks([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
axes[2].tick_params(axis='x', labelsize=14)

# Add the vertical gray line at x=0.35
axes[2].axvline(x=0.035, color='gray', linestyle='-', linewidth=1.5, alpha=0.3)
# Add the "null" and "non-null" labels
axes[2].text(0.031, 0.35, 'null', verticalalignment='center', horizontalalignment='right', fontsize=12, color='gray')
axes[2].text(0.039, 0.35, 'non-null', verticalalignment='center', horizontalalignment='left', fontsize=12, color='gray')

# plt.savefig('1.pdf', format='pdf', bbox_inches='tight', pad_inches=0.1)  # Save as PDF file
plt.tight_layout()
plt.show()


# Plot 2 - for same CP density

import matplotlib.pyplot as plt
import numpy as np

alpha_value = 0.6

# Data for the plots
x = np.array([0, 0.2, 0.4, 0.6, 0.8])
# Binary
y1_1 = np.array([0.063, 0.431, 0.923, 1.000, 1.000])
y2_1 = np.array([0.077, 0.390, 0.919, 1.000, 1.000])
y3_1 = np.array([0.057, 0.353, 0.930, 1.000, 1.000])
# 0-inflated Poisson
y1_2 = np.array([0.000, 0.053, 0.523, 0.942, 0.996])
y2_2 = np.array([0.000, 0.065, 0.592, 0.944, 0.994])
y3_2 = np.array([0.000, 0.044, 0.619, 0.960, 0.998])
# Beta
y1_3 = np.array([0.067, 0.501, 0.980, 1.000, 1.000])
y2_3 = np.array([0.053, 0.463, 0.991, 1.000, 1.000])
y3_3 = np.array([0.051, 0.392, 0.982, 1.000, 1.000])

# Create a figure and two subplots
fig, axes = plt.subplots(1, 3, figsize=(14, 4))  # 1 row, 3 columns

# First plot: Binary
axes[0].set_xlim(-0.07, 0.87)
axes[0].set_ylim(-0.07, 1.07)
axes[0].set_xlabel(r'$\delta_{\rm diff}$', fontsize=15)
axes[0].set_ylabel('Power', fontsize=15)
axes[0].set_title('Binary', fontsize=15)

axes[0].plot([xi - 0.03 for xi in x], y1_1, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[0].scatter([xi - 0.03 for xi in x], y1_1, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[0].plot(x, y2_1, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[0].scatter(x, y2_1, color='purple', s=40, marker='o', alpha=alpha_value)

axes[0].plot([xi + 0.03 for xi in x], y3_1, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[0].scatter([xi + 0.03 for xi in x], y3_1, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[0].axhline(y=1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
axes[0].legend(loc='lower right', fontsize=15)
axes[0].tick_params(axis='y', labelsize=14)
axes[0].tick_params(axis='x', labelsize=14)

# Second plot: 0-inflated Poisson
axes[1].set_xlim(-0.07, 0.87)
axes[1].set_ylim(-0.07, 1.07)
axes[1].set_xlabel(r'$\delta_{\rm diff}$', fontsize=15)
axes[1].set_ylabel('Power', fontsize=15)
axes[1].set_title('Zero-inflated Poisson', fontsize=15)

axes[1].plot([xi - 0.03 for xi in x], y1_2, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[1].scatter([xi - 0.03 for xi in x], y1_2, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[1].plot(x, y2_2, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[1].scatter(x, y2_2, color='purple', s=40, marker='o', alpha=alpha_value)

axes[1].plot([xi + 0.03 for xi in x], y3_2, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[1].scatter([xi + 0.03 for xi in x], y3_2, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[1].axhline(y=1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
# axes[1].legend(loc='upper left', fontsize=12)
axes[1].tick_params(axis='y', labelsize=14)
axes[1].tick_params(axis='x', labelsize=14)

# Third: 0-inflated Poisson
axes[2].set_xlim(-0.07, 0.87)
axes[2].set_ylim(-0.07, 1.07)
axes[2].set_xlabel(r'$\delta_{\rm diff}$', fontsize=15)
axes[2].set_ylabel('Power', fontsize=15)
axes[2].set_title('Beta', fontsize=15)

axes[2].plot([xi - 0.03 for xi in x], y1_3, color='#1f77b4', linestyle='--', linewidth=2, label='n=1000', alpha=alpha_value)
axes[2].scatter([xi - 0.03 for xi in x], y1_3, color='#1f77b4', s=40, marker='s', alpha=alpha_value)

axes[2].plot(x, y2_3, color='purple', linestyle='-.', linewidth=2, label='n=800', alpha=alpha_value)
axes[2].scatter(x, y2_3, color='purple', s=40, marker='o', alpha=alpha_value)

axes[2].plot([xi + 0.03 for xi in x], y3_3, color='#2ca02c', linestyle=':', linewidth=2, label='n=600', alpha=alpha_value)
axes[2].scatter([xi + 0.03 for xi in x], y3_3, color='#2ca02c', s=40, marker='^', alpha=alpha_value)

axes[2].axhline(y=1, color='orange', linestyle='--', linewidth=1.6, alpha=alpha_value)
# axes[2].legend(loc='upper left', fontsize=12)
axes[2].tick_params(axis='y', labelsize=14)
axes[2].tick_params(axis='x', labelsize=14)

# plt.savefig('2.pdf', format='pdf', bbox_inches='tight', pad_inches=0.1)  # Save as PDF file
plt.tight_layout()
plt.show()



