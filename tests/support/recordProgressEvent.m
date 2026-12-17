% Copyright (c) 2026 Andrew Binder

function recordProgressEvent(tc, event)
    % RECORDPROGRESSEVENT progress_fn that keeps every event it receives.
    %   recordProgressEvent(tc, event) appends event to tc.progress_events,
    %   a cell property of the handle test case tc.
    tc.progress_events{end + 1} = event;
end
