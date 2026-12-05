# -*- coding: utf-8 -*-
"""
T1_recalc.py - independent recalculation of the testable quantities of
"The Birth of Time Before the Big Bang" (v10.3, Secs. 6 and 7.3).

Every printed value must reproduce the corresponding number of the paper.
FAIL means either a wrong input constant or an arithmetic slip in the paper.

Inputs (CODATA 2018; Lambda chosen so that S_dS matches the paper's 3.3e122):
    Lambda = 1.09e-52 m^-2   (cosmological constant)
    Delta x = 0.54 m         (Kovachy et al. 2015, wavepacket separation)
    m(Rb-87) = 1.443e-25 kg
"""
import math

LAM  = 1.09e-52
C    = 299792458.0
G    = 6.67430e-11
HBAR = 1.054571817e-34
DX   = 0.54
M_RB = 1.443e-25

# Planck units
l_Pl = math.sqrt(HBAR * G / C**3)
t_Pl = l_Pl / C
E_Pl = math.sqrt(HBAR * C**5 / G)

# Sec. 6: event density of the universal vacuum channel
rho_Lambda = LAM * C**4 / (8.0 * math.pi * G)      # J/m^3 (Lambda*c^2/(8*pi*G) would be mass density)
n_ev       = (rho_Lambda / E_Pl) / t_Pl            # m^-3 s^-1

# Sec. 7.3: decoherence rate of the universal channel, Gamma = eta * n_ev * dx^2
gamma_eta1 = n_ev * DX**2                          # eta = 1
eta_max    = 1.0 / gamma_eta1                      # survival limit

# DSW de Sitter horizon channel, eq. (9) of the paper (= eq. 4.10 of [13])
R_H     = math.sqrt(3.0 / LAM)
gamma_dS = G * M_RB**2 * DX**4 / (HBAR * R_H**5)

# Sec. 6: de Sitter entropy and the identity check
S_dS  = 3.0 * math.pi / (LAM * l_Pl**2)
ratio = (8.0 / 3.0) * S_dS

# Rindler channel: stated literature value (DSW eq. 3.34), not recalculated here
gamma_Rindler = 1.7e-104

checks = [
    ("l_Pl [m]",                        l_Pl,        1.616e-35,  0.01),
    ("t_Pl [s]",                        t_Pl,        5.39e-44,   0.01),
    ("E_Pl [J]",                        E_Pl,        1.956e9,    0.01),
    ("rho_Lambda [J/m^3]",              rho_Lambda,  5.3e-10,    0.05),
    ("n_ev = dn_ev/dt [m^-3 s^-1]",     n_ev,        5.0e24,     0.02),
    ("Gamma(eta=1) [s^-1]",             gamma_eta1,  1.5e24,     0.05),
    ("eta_max",                         eta_max,     6.8e-25,    0.03),
    ("R_H = sqrt(3/Lambda) [m]",        R_H,         1.65e26,    0.01),
    ("Gamma_DSW(dS) [s^-1]",            gamma_dS,    9.1e-159,   0.05),
    ("S_dS",                            S_dS,        3.3e122,    0.03),
    ("rho_Pl/rho_Lambda = (8/3)S_dS",   ratio,       8.82e122,   0.03),
]

print(f"{'quantity':<36}{'computed':>15}{'paper':>14}  status")
print("-" * 76)
all_ok = True
for name, got, ref, tol in checks:
    ok = abs(got / ref - 1.0) <= tol
    all_ok = all_ok and ok
    print(f"{name:<36}{got:>15.3e}{ref:>14.3e}  {'PASS' if ok else 'FAIL'}")

sep = math.log10(1.0 / gamma_dS)
print("-" * 76)
print(f"Gamma_DSW(Rindler) [s^-1] (stated, DSW eq. 3.34)      {gamma_Rindler:.2e}")
print(f"Separation of dS channel vs Kovachy sensitivity:      {sep:.1f} orders"
      f"  (paper: >= 158)")
print("\nRESULT:", "ALL PASS" if all_ok else "SOME CHECKS FAILED - see above")
