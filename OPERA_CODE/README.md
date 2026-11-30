A collection of code for fitting the Shared State Hidden Markov Mixture to cluster opera data.

The main code files are sshhmm.r and sshhmm.c.

The compare*.r files run various comparisons of learned opera clusters to other labels.  baselines.r compares with LDA and LBM.  fitOperas.r fits the sshhmm to the opera data.  fitBaselines.r does the same for LDA and LBM.  simStudy.r reproduces are simulation study on recovering the latent states for simulated SSHHMM data. 
