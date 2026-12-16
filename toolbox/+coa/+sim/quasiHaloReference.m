% Copyright (c) 2026 Andrew Binder

function states = quasiHaloReference(halo, times, config, parameters)
    % QUASIHALOREFERENCE Evaluate the saved DE440 quasi-halo at scenario times.
    %   states = coa.sim.quasiHaloReference(halo, times, config,
    %   parameters) returns the 6-by-N pulsating states [rho; d(rho)/d(tau)]
    %   of the quasi-halo at the 1-by-N scenario solver times (0 at
    %   config.ephemeris_start_et). halo is the struct saved in
    %   data/ephemeris_halo/, and parameters the prepared scenario dynamics
    %   (coa.sim.loadEphemeris).
    %
    %   The quasi-halo is a chain of separately propagated shooting segments.
    %   Each time is evaluated on the segment that contains it, by
    %   propagating emframe.dynamics.pulsatingRotating from one of that
    %   segment's saved samples inside the scenario window. A time exactly at
    %   a patch belongs to the later segment, so the small patch defects
    %   appear as jumps. Times outside the saved segments raise an error.
    %   This is a numerical evaluation of saved data; it implements no
    %   derivation equation. The tether quasi-halo experiment
    %   (experiments/tether_quasi_halo/) uses it for the initial center of
    %   mass and the deviation reference.
    arguments
        halo (1, 1) struct {mustHaveHaloFields}
        times (1, :) double {mustBeReal, mustBeFinite}
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end

    % The saved states are nondimensional in the quasi-halo's scales, which
    % must be the scenario's.
    if halo.length_scale_km ~= config.length_scale || ...
            halo.time_scale_s ~= config.time_scale
        error('coa:sim:quasiHaloReference:ScaleMismatch', ...
              'The quasi-halo and scenario must use the same length and time scales.');
    end

    [sample_time, segment] = locateSegments(halo, times, config);

    % The scenario's own DE440 dynamics, at tighter tolerances than the
    % tether truth so the reference adds negligible error.
    rhs = @(time, state) emframe.dynamics.pulsatingRotating(time, state, parameters);
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    states = zeros(6, numel(times));
    for k = unique(segment)
        query = find(segment == k);
        [anchor_time, anchor] = segmentAnchor(halo, sample_time, k, ...
                                              min(times(query)), config.duration);

        % Queries at the anchor take the saved state. The rest are reached
        % with one solve backward (-1) and one forward (+1), each to the
        % farthest query on its side, then read off the dense output.
        states(:, query(times(query) == anchor_time)) = ...
            repmat(anchor, 1, nnz(times(query) == anchor_time));

        for direction = [-1, 1]
            side = query(direction * (times(query) - anchor_time) > 0);
            if isempty(side)
                continue
            end
            [~, farthest] = max(abs(times(side) - anchor_time));
            target = times(side(farthest));
            solution = ode113(rhs, [anchor_time, target], anchor, ode_options);
            if solution.x(end) ~= target
                error('coa:sim:quasiHaloReference:IncompletePropagation', ...
                      'Quasi-halo propagation stopped before the requested time.');
            end
            states(:, side) = deval(solution, times(side));
        end
    end
end

function [sample_time, segment] = locateSegments(halo, times, config)
    % LOCATESEGMENTS Saved sample times and the segment holding each time.
    %   sample_time is in scenario solver time, one column per segment.
    %   segment(j) is the segment containing times(j); a time exactly at a
    %   patch belongs to the later segment. Errors if any time is outside.
    sample_time = (halo.segment_sample_et_tdb_s - config.ephemeris_start_et) / ...
                  config.time_scale;
    edges = [sample_time(1, :), sample_time(end, end)];
    segment = discretize(times, edges);
    if any(isnan(segment))
        error('coa:sim:quasiHaloReference:OutsideQuasiHalo', ...
              'Requested times must lie within the saved quasi-halo segments.');
    end
end

function [anchor_time, anchor] = segmentAnchor(halo, sample_time, k, first_query, ...
                                               duration)
    % SEGMENTANCHOR Saved sample of segment k to propagate from.
    %   The prepared ephemeris only covers the scenario window [0, duration],
    %   so the anchor is the sample inside it nearest first_query (solver
    %   time); anchor is its 6-by-1 pulsating state.
    inside = find(sample_time(:, k) >= 0 & sample_time(:, k) <= duration);
    if isempty(inside)
        error('coa:sim:quasiHaloReference:NoSampleInWindow', ...
              ['Segment %d has no saved sample inside the scenario window; ' ...
               'lengthen the scenario.'], k);
    end
    [~, nearest] = min(abs(sample_time(inside, k) - first_query));
    anchor_time = sample_time(inside(nearest), k);
    anchor = halo.segment_sample_pulsating(:, inside(nearest), k);
end

function mustHaveHaloFields(halo)
    % Error naming each saved quasi-halo field that quasiHaloReference reads
    % but halo lacks, rather than failing later on a field access.
    required = ["length_scale_km", "time_scale_s", "segment_sample_et_tdb_s", ...
                "segment_sample_pulsating"];
    missing = required(~isfield(halo, required));
    if ~isempty(missing)
        error('coa:sim:quasiHaloReference:MissingField', ...
              'halo requires the field(s) %s.', strjoin(missing, ', '));
    end
end
