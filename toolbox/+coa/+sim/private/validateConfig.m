% Copyright (c) 2026 Andrew Binder

function validateConfig(config)
    % VALIDATECONFIG Require the spring-damper tether model.
    if isempty(fieldnames(config.spring_damper))
        id = 'coa:sim:validateConfig:SpringDamperRequired';
        error(id, 'Pulsating truth requires the spring-damper tether model.');
    end
end
