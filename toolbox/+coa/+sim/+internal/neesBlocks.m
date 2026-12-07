% Copyright (c) 2026 Andrew Binder

function blocks = neesBlocks()
    % NEESBLOCKS Whole-state NEES plus one block per body (position and velocity).
    % Each block has a display name, its state rows and its chi-square dof.
    blocks = struct('name', "All states", 'rows', 1:18, 'dof', 18);
    names = ["Counterweight (1)", "Catch mechanism (2)", "Payload (3)"];
    for body = 1:3
        blocks(end + 1) = struct('name', names(body), ...
                                 'rows', coa.util.bodyRows(body), ...
                                 'dof', 6);
    end
end
