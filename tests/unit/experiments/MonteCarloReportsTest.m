% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MonteCarloReportsTest < matlab.unittest.TestCase
    % Tests for the printed tetherFilterSupport.reports: reportFilterRun's
    % normalized innovation (eq:nis), reportConvergence and reportRelativeState.
    methods (Test)

        function innovationIsNormalizedByItsCovariance(tc)
            % Innovations of 3 and 4 sigma in unlike units give (9 + 16) / 2 = 12.5
            % per row, whatever the units.
            sigma = [1e-6; 200];
            update = struct('truth_state', zeros(18, 1), ...
                            'prior_state', zeros(18, 1), ...
                            'posterior_state', zeros(18, 1), ...
                            'innovation', [3; 4] .* sigma, ...
                            'innovation_covariance', diag(sigma.^2));
            config = coa.sim.ScenarioConfig('measurement_count', 1);

            printed = printReport(@tetherFilterSupport.reports.reportFilterRun, ...
                                  struct('updates', update), config);

            tc.verifySubstring(printed, 'NIS / row');
            tc.verifyMatches(printed, '1\s+210\.00\s+12\.5\s');
        end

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

        function relativeStateReportSaysItsRmsIncludesTheMean(tc)
            % Four runs with the same error have no spread, only a mean: each
            % printed RMS is that error's size, and the report says so.
            state = zeros(18, 1);
            state([4, 14]) = 1;
            endpoint = struct('reference_state', state, 'covariance', eye(18), ...
                              'errors', repmat(1:18, 4, 1), 'label', 'end');
            config = struct('length_scale', 2, 'time_scale', 4);

            printed = printReport(@tetherFilterSupport.reports.reportRelativeState, ...
                                  struct('endpoints', endpoint), config);

            tc.verifySubstring(printed, 'includes the mean error');
            relative = tetherFilterSupport.relativeStateDistribution(endpoint, config);
            for k = 1:6
                tc.verifySubstring(printed, ...
                                   sprintf('  %12.4g  ', abs(relative.errors(1, k))));
            end
        end

    end
end

function printed = printReport(report, varargin) %#ok<INUSD> used in evalc
    % What report prints for these inputs.
    printed = evalc('report(varargin{:})');
end
