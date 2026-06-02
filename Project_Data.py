import numpy as np
import matplotlib.pyplot as plt

# Endpoint weeks and mean % change from the three NEJM trials

# SURMOUNT-1 (Jastreboff et al. 2022) – tirzepatide vs placebo, week 72
surmount1_end_week = 72
surmount1_arms = {
    "Tirzepatide 5 mg (SURMOUNT-1)":  -15.0,
    "Tirzepatide 10 mg (SURMOUNT-1)": -19.5,
    "Tirzepatide 15 mg (SURMOUNT-1)": -20.9,
    "Placebo (SURMOUNT-1)":           -3.1,
}

# STEP 1 (Wilding et al. 2021) – semaglutide vs placebo, week 68
step1_end_week = 68
step1_arms = {
    "Semaglutide 2.4 mg (STEP 1)": -14.9,
    "Placebo (STEP 1)":            -2.4,
}

# SURMOUNT-5 (Aronne et al. 2025) – tirzepatide vs semaglutide, week 72
surmount5_end_week = 72
surmount5_arms = {
    "Tirzepatide 10–15 mg (SURMOUNT-5)": -20.2,
    "Semaglutide 1.7–2.4 mg (SURMOUNT-5)": -13.7,
}

# SCALE (Pi-Sunyer et al. 2015) – liraglutide (Saxenda) vs placebo, week 56
scale_end_week = 56
scale_arms = {
    "Liraglutide 3.0 mg (SCALE / Saxenda)": -8.0,
    "Placebo (SCALE)":                      -2.6,
}

plt.figure(figsize=(8, 5))

# Plot SURMOUNT-1 arms
for label, final_pct in surmount1_arms.items():
    weeks = np.array([0, surmount1_end_week], dtype=float)
    pct_change = np.array([0.0, final_pct], dtype=float)
    plt.plot(weeks, pct_change, linestyle='-', marker='o', label=label)

# Plot STEP 1 arms
for label, final_pct in step1_arms.items():
    weeks = np.array([0, step1_end_week], dtype=float)
    pct_change = np.array([0.0, final_pct], dtype=float)
    plt.plot(weeks, pct_change, linestyle='--', marker='s', label=label)

# Plot SURMOUNT-5 arms
for label, final_pct in surmount5_arms.items():
    weeks = np.array([0, surmount5_end_week], dtype=float)
    pct_change = np.array([0.0, final_pct], dtype=float)
    plt.plot(weeks, pct_change, linestyle='-.', marker='^', label=label)

# Plot SCALE arms
for label, final_pct in scale_arms.items():
    weeks = np.array([0, scale_end_week], dtype=float)
    pct_change = np.array([0.0, final_pct], dtype=float)
    plt.plot(weeks, pct_change, linestyle=':', marker='d', label=label)

plt.xlabel("Week of trial")
plt.ylabel("Mean % change in body weight from baseline")
plt.title("Summary of Mean Weight Change in Selected GLP-1 Obesity Trials")
plt.axhline(0, linewidth=0.8)  # baseline reference line
plt.legend(fontsize=8, loc="best")
plt.tight_layout()

# Save figure for LaTeX
plt.savefig("glp1_mean_weight_change.png", dpi=300)
plt.show()
