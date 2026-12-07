classdef LinearizationTest < matlab.unittest.TestCase
    % Checks the lateral-directional design model at one trim point.
    % Run from the repository root:  results = runtests("tests")
    %
    % The controllers' third lateral output is the asymmetric span command
    % etaa; the Morphing Mixer in gtm_design turns it into etal = etas - etaa
    % and etar = etas + etaa, which reach the aerodynamics and mass model
    % through the FlapsLOB/FlapsROB slots. The design model must therefore
    % use those two channels (not the spoilers) for its etaa column.

    properties (Constant)
        DesignDir = fullfile(fileparts(fileparts(mfilename("fullpath"))), "GTM_DesignSim", "gtm_design")
    end

    methods (TestClassSetup)
        function runSetup(testCase)
            here = pwd;
            testCase.addTeardown(@() cd(here));
            testCase.addTeardown(@() bdclose("all"));
            cd(testCase.DesignDir);
            evalin("base", "setup");
        end
    end

    methods (Test)
        function lateralModelUsesSpanMorphingInputs(testCase)
            cd(testCase.DesignDir);
            rng(0);          % trimgtm_morph draws a random initial guess
            alt = 5000;      % ft
            mor = -12.5;     % symmetric morphing parameter, % (mid-range, away from limits)
            [MWS, ~, ~, err] = trimgtm_morph_try(sas2tas(90, alt), alt, mor, 3);
            testCase.assumeLessThan(err, 1e-3, "trim did not converge");

            [~, ~, latdyn] = linmodel(MWS, 1, 0, 0);
            testCase.verifyEqual(latdyn.InputName(:).', {'Aileron', 'Rudder', 'L Morph', 'R Morph'});

            % Longer right wing -> more lift on the right -> left roll (p_dot < 0),
            % and the reverse for the left wing (GTM 25 %-wing-tip data, alpha > 1 deg).
            B = latdyn.B;
            testCase.verifyGreaterThan(B(2,3), 0, "left span should roll the aircraft right");
            testCase.verifyLessThan(B(2,4), 0, "right span should roll the aircraft left");

            % Column used by linearize_gtm.m for etaa.
            Betaa = B(1:3,4) - B(1:3,3);
            testCase.verifyLessThan(Betaa(2), 0, "positive etaa should roll the aircraft left");
        end
    end
end
