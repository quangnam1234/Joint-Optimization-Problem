"""Panel definitions for digitize.py.

frame  : approximate axes frame (L, T, R, B) in pixels of the source image (refined automatically)
yticks : y tick labels printed in the figure, bottom -> top (read by eye from the PDF); in every
         panel the lowest tick lies on the bottom frame line and ticks are equally spaced
xlim   : x value at the left / right frame line (dBm)
"""
F6 = [15, 17, 19, 21]
FULL = [15, 17, 19, 21, 23, 25]
rng = lambda a, b, s: [a + k * s for k in range(int(round((b - a) / s)) + 1)]

PANELS = [
    # Fig. 3 / Fig. 4 : vector graphics on page 9 (rendered at 300 dpi)
    dict(fig="fig3", panel="-", src=9, frame=(366, 270, 1162, 877), yticks=rng(20000, 45000, 5000), xlim=(15, 25), xs=FULL,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange"), ("seqPS", "green"), ("altPQ", "yellow")]),
    dict(fig="fig4", panel="-", src=9, frame=(1462, 270, 2258, 877), yticks=rng(15000, 45000, 5000), xlim=(15, 25), xs=FULL,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange"), ("seqPS", "green"), ("altPQ", "yellow")]),
    # Fig. 6 : embedded image 0 of page 10 (600 ppi)
    dict(fig="fig6", panel="a", src="img-000.png", frame=(141, 70, 928, 702), yticks=rng(23500, 25000, 500), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    dict(fig="fig6", panel="b", src="img-000.png", frame=(1198, 70, 1985, 701), yticks=rng(22500, 24500, 500), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    dict(fig="fig6", panel="c", src="img-000.png", frame=(150, 1061, 929, 1696), yticks=rng(2500, 5500, 500), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    dict(fig="fig6", panel="d", src="img-000.png", frame=(1208, 1064, 1985, 1695), yticks=rng(5000, 5700, 100), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    dict(fig="fig6", panel="e", src="img-000.png", frame=(140, 2034, 928, 2667), yticks=rng(22500, 24500, 500), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    dict(fig="fig6", panel="f", src="img-000.png", frame=(1197, 2034, 1985, 2667), yticks=rng(22000, 24000, 500), xlim=(15, 21), xs=F6,
         curves=[("PSPSCA", "blue"), ("AQSCA", "orange")]),
    # Fig. 7 : embedded image 1 of page 10
    dict(fig="fig7", panel="a", src="img-001.png", frame=(139, 70, 929, 700), yticks=rng(23500, 26500, 500), xlim=(15, 25), xs=FULL,
         curves=[("JAPQ", "blue"), ("relaxation", "orange")]),
    dict(fig="fig7", panel="b", src="img-001.png", frame=(1196, 71, 1986, 700), yticks=rng(22500, 26000, 500), xlim=(15, 25), xs=FULL,
         curves=[("JAPQ", "blue"), ("relaxation", "orange")]),
    dict(fig="fig7", panel="c", src="img-001.png", frame=(141, 1087, 929, 1720), yticks=rng(22500, 25000, 500), xlim=(15, 25), xs=FULL,
         curves=[("JAPQ", "blue"), ("relaxation", "orange")]),
    dict(fig="fig7", panel="d", src="img-001.png", frame=(1191, 1089, 1986, 1720), yticks=rng(20000, 50000, 5000), xlim=(15, 25), xs=FULL,
         curves=[("JAPQ", "blue"), ("relaxation", "orange")]),
    # Fig. 8 (b),(d),(f) : embedded image 2 of page 11 (blue D=20, orange D=40, yellow D=80 Mbits)
    dict(fig="fig8", panel="b", src="img-002.png", frame=(1190, 88, 1986, 678), yticks=rng(20000, 120000, 20000), xlim=(15, 25), xs=FULL,
         curves=[("D=20Mb", "blue"), ("D=40Mb", "orange"), ("D=80Mb", "yellow")]),
    dict(fig="fig8", panel="d", src="img-002.png", frame=(1218, 1021, 1986, 1611), yticks=rng(4000, 14000, 2000), xlim=(15, 25), xs=FULL,
         curves=[("D=20Mb", "blue"), ("D=40Mb", "orange"), ("D=80Mb", "yellow")]),
    dict(fig="fig8", panel="f", src="img-002.png", frame=(1190, 1964, 1986, 2554), yticks=rng(20000, 60000, 10000), xlim=(15, 25), xs=FULL,
         curves=[("D=20Mb", "blue"), ("D=40Mb", "orange"), ("D=80Mb", "yellow")]),
    # Fig. 9 (b),(d),(f) : embedded image 3 of page 11 (blue E0=0.5, orange E0=0.2, yellow E0=0.05 J)
    dict(fig="fig9", panel="b", src="img-003.png", frame=(1189, 88, 1985, 678), yticks=rng(15000, 50000, 5000), xlim=(15, 25), xs=FULL,
         curves=[("E0=0.5J", "blue"), ("E0=0.2J", "orange"), ("E0=0.05J", "yellow")]),
    dict(fig="fig9", panel="d", src="img-003.png", frame=(1199, 1043, 1985, 1633), yticks=rng(4500, 6500, 500), xlim=(15, 25), xs=FULL,
         curves=[("E0=0.5J", "blue"), ("E0=0.2J", "orange"), ("E0=0.05J", "yellow")]),
    dict(fig="fig9", panel="f", src="img-003.png", frame=(1237, 1978, 2033, 2568), yticks=rng(15000, 40000, 5000), xlim=(15, 25), xs=FULL,
         curves=[("E0=0.5J", "blue"), ("E0=0.2J", "orange"), ("E0=0.05J", "yellow")]),
]
