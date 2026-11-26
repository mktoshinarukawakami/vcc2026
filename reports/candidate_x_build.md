# Candidate X build (k=100 on untested, pb x1.3863)


M estimate from small test: 1.3863 per-context {'A': 1.3863172827811088, 'B': 1.5, 'C': 1.5}


## context A
- collapse: pb max diff 0; max lib rel change 0.0405; mean-of-CPM cos min 0.999995
- diff-space cos min 0.808362
- B 0.180346, claim 0.189837, B/claim 0.9500, rho 0.9500
- n_pred {'median': 6090.5, 'p90': 6432.1, 'max': 7256.0, 'n_over_2000': 300}


## context B
- collapse: pb max diff 0; max lib rel change 0.1914; mean-of-CPM cos min 0.999957
- diff-space cos min 0.402882
- B 0.205402, claim 0.215935, B/claim 0.9512, rho 0.9512
- n_pred {'median': 5147.5, 'p90': 5575.1, 'max': 6215.0, 'n_over_2000': 300}


## context C
- collapse: pb max diff 0; max lib rel change 0.0470; mean-of-CPM cos min 0.999995
- diff-space cos min 0.645406
- B 0.208710, claim 0.219380, B/claim 0.9514, rho 0.9514
- n_pred {'median': 5670.0, 'p90': 5992.2, 'max': 6593.0, 'n_over_2000': 300}


## Post-render re-estimate of M
- measured-claim M per context {'A': 0.9999968781350462, 'B': 0.9993567894127061, 'C': 0.9992846232333167}, min 0.9993 (applied 1.3863)
- worst raw B/claim across contexts: 0.9514 (OK, <=1)
