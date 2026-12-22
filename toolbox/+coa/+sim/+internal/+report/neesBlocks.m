% Copyright (c) 2026 Andrew Binder

function blocks = neesBlocks()
    % NEESBLOCKS Whole-state NEES plus one block per body (position and velocity).
    %   blocks = coa.sim.internal.report.neesBlocks()
    % blocks is a 1x4 struct array: the whole state, then bodies 1-3.
    % Each block has a display name, its state rows and its chi-square dof.
    state_length = coa.util.stateLength();
    blocks = struct('name', "All states", 'rows', 1:state_length, 'dof', state_length);
    names = ["Counterweight (1)", "Catch mechanism (2)", "Payload (3)"];
    for body = 1:3
        blocks(end + 1) = struct('name', names(body), ...
                                 'rows', coa.util.bodyRows(body), ...
                                 'dof', 6);
    end
end
