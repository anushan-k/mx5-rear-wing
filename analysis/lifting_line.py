"""Hand check of the 3D wing: Prandtl lifting-line theory, rectangular wing, section data from the 2D sweep."""
import csv, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__))
rows = sorted([r for r in csv.DictReader(open(os.path.join(here, "section_results.csv"))) if r["case"] == "car"], key=lambda r: float(r["alpha"]))
al = np.array([float(r["alpha"]) for r in rows]); cl = np.array([float(r["Cl"]) for r in rows]); cd = np.array([float(r["Cd"]) for r in rows])
b, c = 1.4, 0.25; AR = b / c
slope_fit = np.polyfit(al, cl, 1)[0]                       # per degree, 0 to 10 degrees
cl4 = float(np.interp(4, al, cl)); a0 = np.degrees(slope_fit)  # per radian
alpha_eff = cl4 / a0                                       # angle above zero lift, radians, at 4 degrees geometric
N = 40
th = np.arange(1, N + 1) * np.pi / (2 * N)                 # half span, odd terms only
n = 2 * np.arange(N) + 1
mu = a0 * c / (4 * b)
A = np.linalg.solve(np.sin(np.outer(th, n)) * (n * mu + np.sin(th)[:, None]), mu * alpha_eff * np.sin(th))
CL = np.pi * AR * A[0]
delta = np.sum(n[1:] * (A[1:] / A[0]) ** 2)
CDi = CL**2 / (np.pi * AR) * (1 + delta)
# profile drag of the section at the lift it really carries
cdp = float(np.interp(CL, cl, cd, left=cd[0]))
print("section: Cl at 4 deg %.3f, lift slope %.4f per deg (%.2f per rad)" % (cl4, slope_fit, a0))
print("aspect ratio %.2f, span efficiency %.3f" % (AR, 1 / (1 + delta)))
print("theory  CL %.3f   CD %.4f (induced %.4f + section %.4f)" % (CL, CDi + cdp, CDi, cdp))
print("3D CFD  CL 1.133   CD 0.0916")
print("difference  CL %+.1f%%   CD %+.1f%%" % (100 * (1.1333 / CL - 1), 100 * (0.09162 / (CDi + cdp) - 1)))
