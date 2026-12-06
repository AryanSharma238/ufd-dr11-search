import datalab as D
cone = D.make("smash_dr2.object", "ra,dec,gmag,rmag,imag,gerr,ebv,prob,sharp,chi",
              lambda d: (d.prob > 0.8) & (d.sharp.abs() < 1) & (d.chi < 3) & (d.gmag < 50) & (d.rmag < 50) & (d.imag < 50),
              ("gmag", "rmag", "imag"), "gerr", ebv="ebv", R={"gmag": 3.186, "rmag": 2.140, "imag": 1.569})
