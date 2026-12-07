% Octave tests for the MATLAB-language helpers that do not need Simulink.
% Run from anywhere:  octave-cli verification/octave/run_tests.m
% (exits with an error, i.e. a nonzero status, if any test fails)

here = fileparts (mfilename ('fullpath'));
root = fileparts (fileparts (here));
addpath (fullfile (root, 'GTM_DesignSim', 'gtm_design', 'mfiles'));
addpath (here);

suites = {'morphing_effect_test', 'helpers_test'};
nfail = 0;
for k = 1:numel (suites)
  [npass, ntotal] = test (suites{k}, 'quiet', stdout);
  printf ('%-22s %d/%d passed\n', suites{k}, npass, ntotal);
  nfail = nfail + (ntotal - npass);
end
if nfail > 0
  error ('%d Octave test(s) failed', nfail);
end
