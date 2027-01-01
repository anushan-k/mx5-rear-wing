"""Bolted joints for the leaning mount (version 2), one upright. M8 8.8. Geometry from the CAD, loads assumed."""
import numpy as np

# N per upright: x to the rear, y up, z sideways (the combined case used in the stress test)
F = np.array([37.5, -400.0, 100.0])
load = np.array([-6.0, 314.0])                                            # midway between the wing bolts, mm
bolts = np.array([(-364.2, -309.7), (-306.8, -326.9), (-341.2, -233.1), (-283.8, -250.3)])
centre = bolts.mean(axis=0)
arm = load - centre

# 1. in the plane of the plate: each bolt takes a quarter of the force plus its share of the twisting moment
Mz = arm[0] * F[1] - arm[1] * F[0]                                        # N mm
r = bolts - centre
turn = Mz / (r ** 2).sum() * np.c_[-r[:, 1], r[:, 0]]
shear = np.linalg.norm(F[:2] / 4 + turn, axis=1)

# 2. out of the plane (sideways). The brace is ignored here, which is the cautious choice.
up = np.array([0.287, 0.958]); across = np.array([0.958, -0.287])         # along the leg and across it
M_bend = F[2] * (arm @ up)                                                # N mm, resisted by the 80 mm spacing
M_twist = F[2] * abs(arm @ across)                                        # resisted by the 60 mm spacing
tension = M_bend / (2 * 80) + M_twist / (2 * 60)

preload = 0.75 * 600 * 36.6                                               # N, 75% of proof
grip = 0.2 * (preload - tension)                                          # friction, mu = 0.2
print("in-plane moment %.0f Nm, sideways moment %.0f Nm" % (abs(Mz) / 1e3, M_bend / 1e3))
print("worst bolt: shear %.0f N, tension %.0f N, friction grip %.0f N, margin %.1f" % (shear.max(), tension, grip, grip / shear.max()))
print("bearing stress %.0f MPa in 12 mm plate" % (shear.max() / (8 * 12)))
