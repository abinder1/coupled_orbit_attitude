% Copyright (c) 2026 Andrew Binder

function reason = trialFailureReason(problem)
    % TRIALFAILUREREASON Reason to reject a trial point that cannot be propagated.
    %   reason = trialFailureReason(problem) describes the MException problem
    %   when a too-large continuation step can cause it: a segment duration
    %   that is not positive, an epoch outside the prepared ephemeris, or a
    %   trajectory that runs into a gravity singularity. A smaller step avoids
    %   all three. Any other error, such as a wrong size or an unknown name, is
    %   not a matter of step size and is rethrown.
    arguments
        problem (1, 1) MException
    end

    step_failures = {'coa:shooting:propagateSegment:InvalidTimeSpan', ...
                     'coa:util:integrateToEnd:IncompletePropagation', ...
                     'emframe:de440:prepareScalar:PreparedOutOfCoverage'};
    if ~ismember(problem.identifier, step_failures)
        rethrow(problem);
    end
    reason = ['trial evaluation failed: ', problem.message];
end
