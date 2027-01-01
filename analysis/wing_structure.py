"""Does a simple wing structure carry the load? Thin carbon skin over a foam core, on two supports.
Hand-style check: thin-walled section properties from the S1223 outline, then beam theory."""
import numpy as np

c, span, t = 250.0, 1400.0, 1.0                    # chord, span, skin thickness (mm): 4 plies of 0.25 woven carbon
E, G, strength = 60e3, 4.5e3, 400.0                # MPa, woven carbon/epoxy, typical; strength is a low value
rho_skin, rho_foam = 1550e-9, 52e-9                # kg/mm^3 (laminate, PVC/PU core)
half = 410.0                                       # support positions either side of the middle
pts = np.loadtxt(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "s1223_coordinates.dat"), skiprows=1) * c
a = np.radians(4); pts = pts @ np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])   # 4 degrees incidence
if np.linalg.norm(pts[0] - pts[-1]) > 1e-6: pts = np.vstack([pts, pts[0]])

seg = np.diff(pts, axis=0); ds = np.linalg.norm(seg, axis=1); mid = (pts[:-1] + pts[1:]) / 2
perim = ds.sum()
yc = (mid[:, 1] * ds).sum() / perim
I = t * ((mid[:, 1] - yc) ** 2 * ds + seg[:, 1] ** 2 * ds / 12).sum()          # bending under downforce
ymax = np.abs(pts[:, 1] - yc).max()
x, y = pts[:-1].T; x2, y2 = pts[1:].T
area = abs((x * y2 - x2 * y).sum()) / 2
J = 4 * area ** 2 * t / perim                                                  # closed section (Bredt)

W = 800.0                                          # N: 646 downforce at 177 km/h plus 3 g on 5 kg of wing
w = W / span; over = span / 2 - half
M_support = w * over ** 2 / 2
M_mid = M_support - w * (2 * half) ** 2 / 8        # negative = sags between supports
M = max(abs(M_support), abs(M_mid))
mid_def = 5 * w * (2 * half) ** 4 / (384 * E * I) - M_support * (2 * half) ** 2 / (8 * E * I)
slope = w * (2 * half) ** 3 / (24 * E * I) - M_support * (2 * half) / (2 * E * I)
tip_def = w * over ** 4 / (8 * E * I) - slope * over
stress = M * ymax / I
q = 0.5 * 1.225 * (177 / 3.6) ** 2
T = q * (c / 1000) ** 2 * (span / 1000) * 0.27 * 1000                          # N mm, pitching moment, Cm about -0.27
twist = np.degrees((T / 2) * (span / 2) / 2 / (G * J))                         # evenly spread torque, one half

skin = perim * span * t * rho_skin
core = area * span * rho_foam
plates = 2 * (120 * 300) * 3 * rho_skin
inserts = 2 * (90 * 80 * 8) * 2700e-9
glue_paint = 0.4
mass = skin + core + plates + inserts + glue_paint
print("perimeter %.0f mm, section area %.0f mm2, I %.3g mm4, J %.3g mm4" % (perim, area, I, J))
print("largest moment %.1f Nm, skin stress %.1f MPa (strength about %d)" % (M / 1e3, stress, strength))
print("sag at middle %.2f mm, tip %.2f mm, twist %.3f deg" % (mid_def, tip_def, twist))
print("mass: skin %.2f, core %.2f, end plates %.2f, inserts %.2f, glue and paint %.1f = %.1f kg" % (skin, core, plates, inserts, glue_paint, mass))
print("first bending frequency of the middle span about %.0f Hz" % (np.pi / 2 * np.sqrt(E * I * 1e-3 / (mass / (span / 1000) * 1e-3) * 1e-3 / (2 * half / 1000) ** 4 * 1e3) if False else (np.pi / 2) * np.sqrt((E * 1e6 * I * 1e-12) / ((mass / (span / 1000)) * (2 * half / 1000) ** 4))))
