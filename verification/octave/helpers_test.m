function helpers_test ()
  % Octave tests for small helpers in GTM_DesignSim/gtm_design/mfiles:
  % sas2tas/tas2sas (synthetic airspeed), layer1atm (standard atmosphere),
  % euler321 (direction cosine matrix).
  % Run all Octave tests with:  octave-cli verification/octave/run_tests.m
end

%!test  # synthetic airspeed equals true airspeed at sea level ...
%! assert (sas2tas (75, 0), 75, 1e-12);
%! # ... and maps every speed to 100 kt TAS at 30,000 ft
%! assert (sas2tas ([60 90 120], 30000), [100 100 100], 1e-12);

%!test  # tas2sas inverts sas2tas on the scheduling grid of trim_gtm.m
%! for h = 0:5000:10000
%!   sas = 60:10:120;
%!   assert (tas2sas (sas2tas (sas, h), h), sas, 1e-9);
%! end

%!test  # 1976 US Standard Atmosphere at sea level
%! y = layer1atm (0, 0);
%! assert (y(1), 0.0023769, 1e-7);   # density, slug/ft^3
%! assert (y(2), 2116.22, 1e-6);     # pressure, lb/ft^2
%! assert (y(3), 288.15, 1e-9);      # temperature, K
%! assert (y(4), 1116.45, 0.01);     # speed of sound, ft/s

%!test  # 1976 US Standard Atmosphere at 3048 m (10,000 ft geometric)
%! y = layer1atm (10000, 0);
%! slug_ft3 = 0.00194032;            # 1 kg/m^3 in slug/ft^3
%! assert (y(1), 0.90464*slug_ft3, 1e-3*0.90464*slug_ft3);
%! assert (y(2), 69682/47.880259, 1e-3*69682/47.880259);
%! assert (y(3), 268.34, 0.01);

%!test  # euler321: identity at zero angles, proper rotation otherwise
%! assert (euler321 ([0 0 0]), eye (3), 0);
%! rand ("state", 1);
%! for k = 1:20
%!   R = euler321 ((rand (3, 1) - 0.5) .* [2*pi; pi; 2*pi]);
%!   assert (R*R.', eye (3), 1e-12);
%!   assert (det (R), 1, 1e-12);
%! end

%!test  # euler321 is the 3-2-1 (yaw-pitch-roll) product R1(phi)*R2(theta)*R3(psi)
%! phi = 0.3;  th = -0.2;  psi = 1.1;
%! R1 = [1 0 0; 0 cos(phi) sin(phi); 0 -sin(phi) cos(phi)];
%! R2 = [cos(th) 0 -sin(th); 0 1 0; sin(th) 0 cos(th)];
%! R3 = [cos(psi) sin(psi) 0; -sin(psi) cos(psi) 0; 0 0 1];
%! assert (euler321 ([phi th psi]), R1*R2*R3, 1e-14);
