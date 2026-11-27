function [scale, score] = tune_weighted_gain(plant, modes, gain, feasible)
grid = sort(unique([logspace(-1.3,0.9,91) 1]));
scores = arrayfun(@objective,grid);
[score,index] = min(scores);
assert(isfinite(score),'No admissible gain scale was found.');
scale = grid(index);
if index>1 && index<numel(grid) && all(isfinite(scores(index-1:index+1)))
    [candidate,value] = fminbnd(@objective,grid(index-1),grid(index+1),optimset('TolX',1e-7,'Display','off'));
    if value<score
        scale = candidate;
        score = value;
    end
end

    function value = objective(multiplier)
        value = Inf;
        scaled = multiplier*gain;
        if ~feasible(scaled)
            return;
        end
        value = 0;
        for mode = modes.'
            feedback = mode*scaled;
            closedLoop = plant.F-plant.Gk*feedback;
            if max(abs(eig(closedLoop)))>=1-1e-8
                value = Inf;
                return;
            end
            stage = plant.Q+feedback'*plant.R*feedback;
            cost = dlyap(closedLoop',stage);
            value = value+trace(cost(1:6,1:6));
        end
    end
end
