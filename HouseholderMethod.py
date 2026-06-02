import numpy as np
import matplotlib.pyplot as plt
import csv


def read_timeseries_csv(path):
    with open(path, newline='') as f:
        reader = csv.DictReader(f)
        weeks = []
        arms = [c for c in reader.fieldnames if c.lower() != "week"]
        rows = []
        for row in reader:
            weeks.append(float(row["week"]))
            rows.append([float(row[a]) if row[a] != "" else np.nan for a in arms])
    weeks = np.array(weeks, float)
    X_raw = np.array(rows, float)  
    return weeks, arms, X_raw


def interp_to_grid_with_hold(weeks, X_raw, grid):

    X_grid = np.empty((grid.size, X_raw.shape[1]), float)

    for j in range(X_raw.shape[1]):
        m = ~np.isnan(X_raw[:, j])
        w = weeks[m]
        y = X_raw[m, j]

        if y.size == 0:
            X_grid[:, j] = 0.0
            continue

        X_grid[:, j] = np.interp(grid, w, y, left=y[0], right=y[-1])

    return X_grid  


def make_matrix_rows_are_arms(X_time_by_arm):
    return X_time_by_arm.T  


def column_center(X):
    return X - np.mean(X, axis=0, keepdims=True)


def householder_tridiagonal(A):

    A = np.array(A, float)
    n = A.shape[0]
    QH = np.eye(n)

    for k in range(n - 2):
        x = A[k+1:, k]
        normx = np.linalg.norm(x)
        if normx == 0.0:
            continue

        alpha = -np.sign(x[0]) * normx
        if alpha == 0.0:
            alpha = -normx

        v = x.copy()
        v[0] -= alpha
        v_norm = np.linalg.norm(v)
        if v_norm == 0.0:
            continue
        v /= v_norm

        u = np.zeros(n)
        u[k+1:] = v

        Au = A @ u
        A -= 2.0 * np.outer(u, Au)
        A -= 2.0 * np.outer(Au, u)
        A += 4.0 * (u @ Au) * np.outer(u, u)

        QH -= 2.0 * np.outer(QH @ u, u)

        A[np.abs(A) < 1e-14] = 0.0

    return A, QH


def power_method(A, x0=None, N=2000, tol=1e-12):
    n = A.shape[0]
    x = np.ones(n) if x0 is None else np.array(x0, float)
    x = x / np.linalg.norm(x)

    mu_prev = 0.0
    for _ in range(N):
        y = A @ x
        normy = np.linalg.norm(y)
        if normy == 0.0:
            break
        x = y / normy
        mu = float(x @ (A @ x))  

        if abs(mu - mu_prev) < tol:
            break
        mu_prev = mu

    return mu, x


def qr_eigen(A, max_iter=2000, tol=1e-12):

    Ak = np.array(A, float)
    n = Ak.shape[0]
    Qacc = np.eye(n)

    for _ in range(max_iter):
        Qk, Rk = np.linalg.qr(Ak)
        Ak1 = Rk @ Qk
        Qacc = Qacc @ Qk

        off = Ak1 - np.diag(np.diag(Ak1))
        if np.linalg.norm(off, ord='fro') < tol:
            Ak = Ak1
            break

        Ak = Ak1

    evals = np.diag(Ak)
    return evals, Qacc


def load_and_unify_trials(trial_files):

    trials = []
    all_weeks = []

    for label, path in trial_files:
        weeks, arms, X_raw = read_timeseries_csv(path)
        trials.append((label, weeks, arms, X_raw))
        all_weeks.append(weeks)

    all_weeks = np.concatenate(all_weeks)
    w_min = int(np.nanmin(all_weeks))
    w_max = int(np.nanmax(all_weeks))
    grid = np.arange(w_min, w_max + 1, 1, dtype=float)

    X_blocks = []
    arm_labels = []

    for label, weeks, arms, X_raw in trials:
        X_grid = interp_to_grid_with_hold(weeks, X_raw, grid)  # time-by-arm

        prefixed = [f"{label}: {a}" for a in arms]

        X_blocks.append(X_grid)
        arm_labels.extend(prefixed)

    X_all = np.concatenate(X_blocks, axis=1)

    return grid, arm_labels, X_all


if __name__ == "__main__":

    trial_files = [
        ("SURMOUNT-1", "surmount1_timeseries.csv"),
        ("STEP-1",     "step1_timeseries.csv"),
        ("SCALE",      "scale_timeseries.csv"),
    ]

    weeks_grid, arm_names, X_time_by_arm = load_and_unify_trials(trial_files)

    X = make_matrix_rows_are_arms(X_time_by_arm)

    Xc = column_center(X)

    n = Xc.shape[0]  
    C = (Xc.T @ Xc) / (n - 1)

    Ttri, QH = householder_tridiagonal(C)

    lam1_T, v1_T = power_method(Ttri)
    v1_C = QH @ v1_T

    first_nonzero = np.flatnonzero(np.abs(v1_C) > 1e-15)
    if first_nonzero.size > 0 and v1_C[first_nonzero[0]] < 0:
        v1_C = -v1_C

    evals_T, Q_T = qr_eigen(Ttri)
    evecs_C = QH @ Q_T

    idx = np.argsort(evals_T)[::-1]
    evals_T = evals_T[idx]
    evecs_C = evecs_C[:, idx]

    lam1_QR = float(evals_T[0])
    v1_QR_C = evecs_C[:, 0]

    plt.figure()
    plt.plot(weeks_grid, v1_C, linewidth=2)
    plt.xlabel("Week")
    plt.ylabel("Dominant time pattern (arbitrary units)")
    plt.title("Unified GLP-1 Trials: Dominant time-pattern of weight change")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()

    scores = (Xc @ v1_C)
    print("\nUnified arms:")
    for name, sc in zip(arm_names, scores):
        print(f"  {name:>35s}: {sc: .4f}")
        
    plt.figure(figsize=(8, 4.8))
    plt.plot(weeks_grid, v1_C, linewidth=2)
    plt.xlabel("Week")
    plt.ylabel("Dominant time pattern (arbitrary units)")
    plt.title("Unified GLP-1 Trials: Dominant time pattern of weight change")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("dominant_time_pattern_unified.png", dpi=300)
    plt.show()


    plt.figure(figsize=(9, 4.8))
    plt.bar(arm_names, scores)
    plt.axhline(0, linewidth=0.8)
    plt.ylabel("Projection score onto dominant pattern")
    plt.title("Unified GLP-1 Trials: Projection scores onto dominant time pattern")
    plt.xticks(rotation=35, ha="right", fontsize=8)
    plt.tight_layout()
    plt.savefig("projection_scores_unified.png", dpi=300)
    plt.show()


    var_expl_power = lam1_T / np.trace(C)
    var_expl_qr = lam1_QR / np.trace(C)

    print(f"\nPower method dominant eigenvalue (on T): {lam1_T:.6f}")
    print(f"QR method dominant eigenvalue (on T):    {lam1_QR:.6f}")
    print(f"Approx. variance explained (Power): {100*var_expl_power:.2f}%")
    print(f"Approx. variance explained (QR):    {100*var_expl_qr:.2f}%")

