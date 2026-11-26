# Coverage / sigma-injection verification (Jurkat + RPE1 harness)

sigma=1.5, sign_accuracy=0.487 (oracle delta at measured orion-transfer noise), gate=control CPM>=5.0, n_genes swept=[150, 254, 400].

  line     config  nmae_raw  pds_cosine  reach_raw  fid_raw  sig_jaccard_raw
Jurkat   baseline  1.170735    1.000000   0.097620 0.691728         0.077059
Jurkat sigma_n150  1.179957    1.000000   0.098085 0.691163         0.077181
Jurkat sigma_n254  1.186687    1.000000   0.100004 0.690352         0.077212
Jurkat sigma_n400  1.193527    1.000000   0.097105 0.688777         0.077198
  RPE1   baseline  1.173314    0.985546   0.072152 0.703347         0.073457
  RPE1 sigma_n150  1.179143    0.985605   0.073899 0.703150         0.073554
  RPE1 sigma_n254  1.181824    0.985488   0.076883 0.702553         0.073553
  RPE1 sigma_n400  1.184115    0.985546   0.079813 0.701397         0.073577


## Invariance checks (vs baseline, same line)

- Jurkat sigma_n150: dPDS=0.000e+00  dMSE=nan  dNMAE=+0.0092  dFID=-0.0006  dREACH=+0.0005  dJAC=+0.0001
- Jurkat sigma_n254: dPDS=0.000e+00  dMSE=nan  dNMAE=+0.0160  dFID=-0.0014  dREACH=+0.0024  dJAC=+0.0002
- Jurkat sigma_n400: dPDS=0.000e+00  dMSE=nan  dNMAE=+0.0228  dFID=-0.0030  dREACH=-0.0005  dJAC=+0.0001
- RPE1 sigma_n150: dPDS=5.875e-05  dMSE=nan  dNMAE=+0.0058  dFID=-0.0002  dREACH=+0.0017  dJAC=+0.0001
- RPE1 sigma_n254: dPDS=-5.875e-05  dMSE=nan  dNMAE=+0.0085  dFID=-0.0008  dREACH=+0.0047  dJAC=+0.0001
- RPE1 sigma_n400: dPDS=0.000e+00  dMSE=nan  dNMAE=+0.0108  dFID=-0.0019  dREACH=+0.0077  dJAC=+0.0001