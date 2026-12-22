% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MonteCarloReportsTest < matlab.unittest.TestCase
    % Tests for the printed tetherFilterSupport.reports: reportConvergence
    % (eq:pf-iekf-stop).
    methods (Test)

        function countsUpdatesThatDidNotConverge(tc)
            % Two of the six updates used every iteration; the ordinary EKF has
            % no convergence test, so nothing is printed for it.
            report = @tetherFilterSupport.reports.reportConvergence;
            monte_carlo.converged = logical([1, 0, 1; 1, 1, 0]);

            printed = printReport(report, monte_carlo, struct('ekf_iterations', 5));
            tc.verifySubstring(printed, '2 of 6 updates did not converge in 5');

            printed = printReport(report, monte_carlo, struct('ekf_iterations', 1));
            tc.verifyEmpty(printed);
        end

    end
end

function printed = printReport(report, varargin) %#ok<INUSD> used in evalc
    % What report prints for these inputs.
    printed = evalc('report(varargin{:})');
end
