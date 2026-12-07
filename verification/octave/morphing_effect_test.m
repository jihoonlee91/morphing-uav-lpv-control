function morphing_effect_test ()
  % Octave tests for GTM_DesignSim/gtm_design/mfiles/morphing_effect.m
  % (the same code runs inside the MorphingEffectsInertia block of gtm_design.mdl).
  % Run all Octave tests with:  octave-cli verification/octave/run_tests.m
end

%!test  # nominal span: no change in CG or inertia
%! [dI, dCG] = morphing_effect ([0 0]);
%! assert (dI, zeros (1, 6), 1e-12);
%! assert (dCG, zeros (3, 1), 0);

%!test  # symmetric morphing keeps the lateral CG where it was
%! [~, dCG] = morphing_effect ([-12.5 -12.5]);
%! assert (dCG(2), 0, 0);

%!test  # left/right mirror image: lateral CG shift flips sign, the rest is equal
%! [dIl, dCGl] = morphing_effect ([-25 0]);
%! [dIr, dCGr] = morphing_effect ([0 -25]);
%! assert (dCGr, [1; -1; 1] .* dCGl, 1e-15);
%! assert (dIr([2 4]), dIl([2 4]), 1e-12);                     # Iyy, Ixz
%! assert (dIr([5 6]), -dIl([5 6]), 0.01 * abs (dIl([5 6])));  # Iyz, Ixy (nominal CG is 0.14 in off-center)

%!test  # CG shift is linear in the span parameters
%! [~, a] = morphing_effect ([-10 0]);
%! [~, b] = morphing_effect ([0 -6]);
%! [~, c] = morphing_effect ([-10 -6]);
%! assert (c, a + b, 1e-15);

%!test  # retracting both tips moves mass inboard: roll and yaw inertia drop
%! dI = morphing_effect ([-25 -25]);
%! assert (dI(1) < 0 && dI(3) < 0);

%!test  # independent formula: the tips translate rigidly, so only parallel-axis terms change
%! lb2slug = 1/32.174;
%! m = 57.75*lb2slug;  ml = 0.81*lb2slug;  mr = ml;  mb = m - ml - mr;
%! b = 6.8488;  Lambda = 28.43*pi/180;  Gamma = 5*pi/180;
%! rcm0 = [-(4.5462 + 0.9153*0.2199); -0.1416/12; -0.9761];
%! ddrcm = [0.148; 0.628; 0.032]/12;       # CG shift of the GTM 25 %-wing-tip-off case
%! rl0 = rcm0 - (m/ml - 1)*ddrcm;          # tip CG from the mass balance
%! rr0 = diag ([1 -1 1])*rl0;
%! rb = (m*rcm0 - ml*rl0 - mr*rr0)/mb;
%! S = @(mass, r) mass*((r.'*r)*eye (3) - r*r.');
%! for eta = [-25 -5; -12.5 -12.5; 0 -20; -3 -17].'
%!   drl = -(eta(1)/25)*[b*tan(Lambda)/8;  b/8; b*tan(Gamma)/(8*cos(Lambda))];   # x along the sweep, as in the papers
%!   drr = -(eta(2)/25)*[b*tan(Lambda)/8; -b/8; b*tan(Gamma)/(8*cos(Lambda))];
%!   rl = rl0 + drl;  rr = rr0 + drr;
%!   rcm = (ml*rl + mr*rr + mb*rb)/m;
%!   dJ = S(ml, rl - rcm) - S(ml, rl0 - rcm0) + S(mr, rr - rcm) - S(mr, rr0 - rcm0) ...
%!        + S(mb, rb - rcm) - S(mb, rb - rcm0);
%!   [dI, dCG] = morphing_effect (eta);
%!   assert (dCG, rcm - rcm0, 1e-14);
%!   assert (dI, [dJ(1,1) dJ(2,2) dJ(3,3) -dJ(1,3) -dJ(2,3) -dJ(1,2)], 1e-12);
%! end
