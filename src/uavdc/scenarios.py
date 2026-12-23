"""Sensor layouts of Fig. 2 / Fig. 5.

The paper does not list the coordinates. They were digitised from the vector
figures of the PDF (rendered at 400-600 dpi, circle centres found with a
Hough transform, pixel->metre map from the axis box). Expected digitising
error: about +-2 m (Case 1, 3) and +-0.5 m (Case 2).
"""
import numpy as np

# Case 1 (Fig. 2 = Fig. 5(a),(b)): 20 sensors uniformly spread in 1000 m x 1000 m
CASE1 = np.array([
    [-9.9, 460.6], [-381.2, 430.7], [391.6, 418.8], [-223.8, 342.3],
    [-245.5, 331.5], [156.0, 314.8], [86.2, 116.5], [6.1, 85.4],
    [199.3, 49.6], [-54.2, 47.2], [-276.6, -26.9], [252.1, -148.7],
    [-1.4, -149.9], [254.9, -243.1], [180.5, -245.5], [-159.8, -249.1],
    [-337.9, -256.3], [460.4, -304.1], [209.7, -350.7], [146.6, -361.4],
])

# Case 2 (Fig. 5(c),(d)): 5 sensors grouped in the upper-right of a 150 m x 150 m area
CASE2 = np.array([
    [99.2, 67.0], [95.0, 83.7], [106.3, 61.3], [101.8, 118.5], [69.8, 56.5],
])

# Case 3 (Fig. 5(e),(f)): two groups of 10 sensors (lower-left / upper-right)
CASE3 = np.array([
    [264.1, 275.5], [280.4, 267.5], [187.6, 331.2], [275.4, 299.4],
    [181.3, 208.6], [210.2, 240.4], [374.5, 170.4], [373.3, 270.7],
    [368.3, 414.0], [202.6, 324.8],
    [-216.4, -402.9], [-234.0, -342.4], [-259.1, -304.1], [-180.1, -334.4],
    [-251.6, -414.0], [-289.2, -272.3], [-192.6, -273.9], [-397.1, -342.4],
    [-350.7, -302.5], [-404.6, -242.0],
])

# start / end points (red stars in Fig. 2 and Fig. 5)
_SE_BIG_ID = ((-500.0, -500.0), (-500.0, -500.0))
_SE_BIG_DIFF = ((-500.0, -500.0), (500.0, -500.0))
_SE_SMALL_ID = ((-150.0, -150.0), (-150.0, -150.0))
_SE_SMALL_DIFF = ((-150.0, -150.0), (150.0, -150.0))

SCENARIOS = {
    # name: (sensors, start, end)
    "case1_id": (CASE1, *_SE_BIG_ID),
    "case1_diff": (CASE1, *_SE_BIG_DIFF),   # = Fig. 2 (default scenario of Fig. 3/4)
    "case2_id": (CASE2, *_SE_SMALL_ID),
    "case2_diff": (CASE2, *_SE_SMALL_DIFF),
    "case3_id": (CASE3, *_SE_BIG_ID),
    "case3_diff": (CASE3, *_SE_BIG_DIFF),
}


def get_scenario(name: str):
    W, s, e = SCENARIOS[name]
    return W.copy(), np.array(s, float), np.array(e, float)
