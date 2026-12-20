function stop = crb_opt_output_func(~, optimValues, state)
    persistent history

    stop = false;
    switch state
        case 'init'
            history = [];
        case 'iter'
            history(end+1) = optimValues.fval;
        case 'done'
            assignin('base', 'cost_history', history);
    end
end