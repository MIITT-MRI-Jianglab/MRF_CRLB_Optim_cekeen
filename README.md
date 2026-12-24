# MRF_CRLB_Optim_cekeen
A MATLAB codebase for optimizing Magnetic Resonance Fingerprinting (MRF) flip angle and quadratic RF phase increment schedules using Cramer-Rao lower bound (CRLB) minimization (https://doi.org/10.1002/mrm.70671).

Schedule optimization uses the fmincon() function from MATLAB's Optimization Toolbox with an SQP solver. This implementation of SQP is generally robust to variable and constraint scaling and uses a merit function based line-search, however, its gradient calculation uses a finite difference method, leading to lengthy optimization times. In the future, we hope to release a faster python implementation with auto-differentiation.
