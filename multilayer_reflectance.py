#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
def r_te(qi, qj):
    """TE Fresnel reflection (using q = sqrt(kp**2 - eps*k0**2)/k0)."""
    return (qi - qj) / (qi + qj)

def r_tm(qi, qj, ei, ej):
    """TM Fresnel reflection (using q = sqrt(kp**2 - eps*k0**2)/k0)."""
    return (qi/ei - qj/ej) / (qi/ei + qj/ej)

def RF_multilayer(n_list, d_list, polarization, k0, kp, target_layer):
    """
    RF: reflection looking downward starting from target_layer.
    n_list: [n1, n2, ..., nN] (N layers, last is substrate)
    d_list: [d1, d2, ..., d_{N-1}] (thicknesses, last has no thickness)
    target_layer: index where you站著往下看 (0-based)
    """
    e_list = [n**2 for n in n_list]
    kp2 = kp**2
    r_eff = 0.0 + 0.0j

    # 從最底層往上到 target_layer
    for L in range(len(n_list)-1, target_layer, -1):
        eps_up   = e_list[L-1]
        eps_down = e_list[L]

        q_up   = np.sqrt(kp2 - eps_up   * k0**2 + 0j) / k0
        q_down = np.sqrt(kp2 - eps_down * k0**2 + 0j) / k0
        xL     = np.exp(-q_up * k0 * d_list[L-1])

        if polarization.upper() == "TE":
            wn = q_down / q_up
        else:  # TM
            wn = (q_down / q_up) * (eps_up / eps_down)

        wm = 1.0
        wp = wm + wn
        wq = wm - wn

        al = (wp + r_eff * wq) / 2.0
        bl = (wq + r_eff * wp) / 2.0
        r_eff = xL * (bl / al) * xL

    return r_eff


def RB_multilayer(n_list, d_list, polarization, k0, kp, target_layer):
    """
    RB: reflection looking upward starting from target_layer.
    n_list: [n1, n2, ..., nN] (N layers, last is substrate)
    d_list: [d1, d2, ..., d_{N-1}] (thicknesses, last has no thickness)
    target_layer: index where you站著往上看 (0-based)
    """
    e_list = [n**2 for n in n_list]
    kp2 = kp**2
    r_eff = 0.0 + 0.0j

    # 從最上層往下到 target_layer
    for L in range(0, target_layer):
        eps_up   = e_list[L]
        eps_down = e_list[L+1]

        q_up   = np.sqrt(kp2 - eps_up   * k0**2 + 0j) / k0
        q_down = np.sqrt(kp2 - eps_down * k0**2 + 0j) / k0
        xL     = np.exp(-q_up * k0 * d_list[L])

        if polarization.upper() == "TE":
            wn = q_up / q_down
        else:  # TM
            wn = (q_up / q_down) * (eps_down / eps_up)

        wm = 1.0
        wp = wm + wn
        wq = wm - wn

        bl = (wq + wp * xL * r_eff * xL)
        al = (wp + wq * xL * r_eff * xL)
        r_eff = bl / al

    return r_eff


def main():
    n_list = [1.0, 1.5, 0.1+10.0j]  # refractive indices (最後一層是 substrate)
    d_list = [0.0, 500e-9]  # thicknesses (最後一層無厚度)

    wl_min, wl_max, points = 400e-9, 1000e-9, 500
    wl = np.linspace(wl_min, wl_max, points)
    k0 = 2*np.pi / wl
    theta = 30.0  # normal incidence
    kp = n_list[0] * k0 * np.sin(theta)

    r_RF = np.empty(points, dtype=complex)
    for i in range(points):
        # RF: 從頂層往下
        r_RF[i] = RF_multilayer(n_list, d_list, "TE", k0[i], kp[i], target_layer=0)

    fig, axs = plt.subplots(2, 1, figsize=(9,8), sharex=True)
    axs[0].plot(wl*1e9, np.abs(r_RF), label="|r| (magnitude)")
    axs[0].set_ylabel("|r|")
    axs[0].set_title("Reflection coefficient magnitude")
    axs[0].grid(True)
    axs[0].legend()

    axs[1].plot(wl*1e9, np.angle(r_RF), label="arg(r) (phase)")
    axs[1].set_xlabel("Wavelength (nm)")
    axs[1].set_ylabel("Phase (rad)")
    axs[1].set_title("Reflection coefficient phase")
    axs[1].grid(True)
    axs[1].legend()

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
