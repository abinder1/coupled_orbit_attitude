% Copyright (c) 2026 Andrew Binder

function update = mapUpdate(update, map)
    % MAPUPDATE Apply the map to fixed-scale rotating coordinates to an update.
    %   update = coa.sim.internal.report.mapUpdate(update, map) is
    %   coa.sim.internal.report.reportingUpdate, which documents update, for a
    %   caller that has the 18x18 map of its time.
    %   Implements eq:pf-reporting-map (docs/derivations/pulsating_filter.tex).

    % States map by J, covariances by J P J', and the gain's state rows by J.
    update.truth_state = map * update.truth_state;
    update.prior_state = map * update.prior_state;
    update.posterior_state = map * update.posterior_state;
    update.posterior_covariance = map * update.posterior_covariance * map';
    update.gain = map * update.gain;
end
