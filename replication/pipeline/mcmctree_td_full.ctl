      seed = 456
    seqfile = midC_continuous_ZGY_td.aln
   treefile = start_cont_td.nwk
    outfile = out

    usedata = 1
     ndata = 1
    clock = 2
  TipDate = 1 100
  RootAge = 'B(13.99, 25, 0.01, 0.01)'

    model = 4
    alpha = 0.5
    ncatG = 5
cleandata = 0

 BDparas = 0.056 0.028 0.1 1
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 360 1 1
sigma2_gamma = 1 1 1

    print = 2
   noisy = 3
   burnin = 20000
 sampfreq = 4
  nsample = 80000
