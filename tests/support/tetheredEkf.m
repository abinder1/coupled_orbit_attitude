% Copyright (c) 2026 Andrew Binder

function d = tetheredEkf(time, packed, eta, rate, fn, varargin)
    % TETHEREDEKF tetheredThreeBodyEkfPropagation with the fixture spring-damper.
    %   d = tetheredEkf(time, packed, eta, rate, fn) propagates with the
    %   spring-damper of tetheredEkfInputs; an optional sixth input is the
    %   process noise.
    inputs = testInputs.tetheredEkfInputs();
    model = struct('mass_2_fraction', eta, 'tether_length_rate', rate, ...
                   'accel_fn', fn, 'spring_damper', inputs.spring);
    if ~isempty(varargin)
        model.process_noise = varargin{1};
    end
    d = tetheredThreeBodyEkfPropagation(time, packed, model);
end
