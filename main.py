
import numpy as np
import matplotlib.pyplot as plt

SIGMA, S0, ALBEDO = 5.670374e-8, 1361.0, 0.30
CP, G, PS = 1004.0, 9.81, 1.0e5
N = 30                       # atmospheric layers (index 0 = top)
GAMMA = 6.5                  # critical lapse rate, K/km
H_SCALE = 7.5                # scale height, km
CS = 1.0e6                   # surface heat capacity, J/m^2/K (small, for fast equilibrium)

TAU_CO2 = 0.8                # well-mixed (CO2-like) longwave optical depth
TAU_WV0 = 0.85               # water-vapour optical depth at the reference surface temperature
WV_RATE = 0.07               # fractional increase of water vapour per K (Clausius-Clapeyron)
TARGET_FORCING = 3.7         # W/m^2, forcing used for the perturbation (CO2 doubling value)

p_edge = np.linspace(0.0, PS, N + 1)
p_mid = 0.5 * (p_edge[:-1] + p_edge[1:])
DP = PS / N
C_AIR = CP * DP / G
Z = -H_SCALE * np.log(p_mid / PS)                    # layer heights, km
Z[Z < 0] = 0.0


def layer_tau(tau_co2, Ts, wv_ref):
    """Optical depth of each layer. wv_ref=None means no water-vapour feedback."""
    co2 = tau_co2 * DP / PS
    wv = TAU_WV0 * ((p_edge[1:] / PS) ** 4 - (p_edge[:-1] / PS) ** 4)
    if wv_ref is not None:
        wv = wv * np.exp(WV_RATE * (Ts - wv_ref))
    return co2 + wv


def fluxes(T, Ts, tau):
    """Return heating of each layer (W/m^2), downward LW at the surface, OLR."""
    eps = 1.0 - np.exp(-1.66 * tau)                  # 1.66 = diffusivity factor
    B = SIGMA * T ** 4
    up, dn = np.empty(N + 1), np.empty(N + 1)
    up[N] = SIGMA * Ts ** 4
    for i in range(N - 1, -1, -1):
        up[i] = up[i + 1] * (1 - eps[i]) + eps[i] * B[i]
    dn[0] = 0.0
    for i in range(N):
        dn[i + 1] = dn[i] * (1 - eps[i]) + eps[i] * B[i]
    absorbed = up[1:] + dn[:-1] - up[:-1] - dn[1:]
    return absorbed, dn[N], up[0]


def convective_adjust(T, Ts):
    X = np.append(T, Ts)
    C = np.append(C_AIR * np.ones(N), CS)
    z = np.append(Z, 0.0)
    for _ in range(100):
        changed = False
        for i in range(N - 1, -1, -1):               # pair: upper i, lower i+1
            limit = GAMMA * (z[i] - z[i + 1])
            if X[i + 1] - X[i] > limit + 1e-9:
                tot = C[i] + C[i + 1]
                mean = (C[i] * X[i] + C[i + 1] * X[i + 1]) / tot
                X[i] = mean - limit * C[i + 1] / tot
                X[i + 1] = X[i] + limit
                changed = True
        if not changed:
            break
    return X[:N], X[N]


def equilibrium(tau_co2, wv_ref=None, steps=4000, dt=43200.0):
    T, Ts = np.full(N, 250.0), 288.0
    for _ in range(steps):
        absb, dn_sfc, olr = fluxes(T, Ts, layer_tau(tau_co2, Ts, wv_ref))
        T = T + dt * absb / C_AIR
        Ts = Ts + dt * ((1 - ALBEDO) * S0 / 4 + dn_sfc - SIGMA * Ts ** 4) / CS
        T, Ts = convective_adjust(T, Ts)
    imbalance = (1 - ALBEDO) * S0 / 4 - olr
    return T, Ts, imbalance


def forcing(T, Ts, d_tau, wv_ref):
    base = fluxes(T, Ts, layer_tau(TAU_CO2, Ts, wv_ref))[2]
    pert = fluxes(T, Ts, layer_tau(TAU_CO2 + d_tau, Ts, wv_ref))[2]
    return base - pert


# 1. Baseline climate
T0, Ts0, imb0 = equilibrium(TAU_CO2)
print(f"Baseline surface temperature: {Ts0:.1f} K   (TOA imbalance {imb0:+.3f} W/m^2)")

# 2. Find the optical-depth increase that gives the target forcing (bisection)
lo, hi = 0.0, 1.0
for _ in range(40):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if forcing(T0, Ts0, mid, None) < TARGET_FORCING else (lo, mid)
d_tau = 0.5 * (lo + hi)
F = forcing(T0, Ts0, d_tau, None)
print(f"Optical-depth increase {d_tau:.3f} gives radiative forcing {F:.2f} W/m^2")

# 3. Response without and with water-vapour feedback
T1, Ts1, imb1 = equilibrium(TAU_CO2 + d_tau)                    # Planck + lapse rate only
T2, Ts2, imb2 = equilibrium(TAU_CO2 + d_tau, wv_ref=Ts0)         # with water-vapour feedback
dT_nofb, dT_fb = Ts1 - Ts0, Ts2 - Ts0
print(f"Warming without feedback:           {dT_nofb:.2f} K  ({dT_nofb / F:.2f} K per W/m^2)")
print(f"Warming with water-vapour feedback: {dT_fb:.2f} K  ({dT_fb / F:.2f} K per W/m^2)")
print(f"Feedback amplification factor: {dT_fb / dT_nofb:.2f}")

# 4. Plot temperature profiles
plt.figure(figsize=(5, 6))
for T, Ts, label in [(T0, Ts0, "baseline"), (T1, Ts1, "forcing, no feedback"),
                     (T2, Ts2, "forcing + water vapour")]:
    plt.plot(np.append(T, Ts), np.append(Z, 0.0), label=label)
plt.xlabel("Temperature (K)")
plt.ylabel("Height (km)")
plt.legend()
plt.title("Radiative-convective equilibrium")
plt.tight_layout()
plt.savefig("rce_profiles.png", dpi=150)
print("Saved rce_profiles.png")
