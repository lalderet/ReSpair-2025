function T = simpleFastMarching(v, source, h)
% simpleFastMarching computes the travel time field using a basic Fast Marching
% method for a 2D domain with uniform grid spacing and a horizontally layered
% velocity model.
%
% Inputs:
%   v      - Velocity model as a 2D matrix (size: nRows x nCols). (Units: e.g., m/s)
%   source - A two-element vector [i, j] giving the grid index of the source.
%   h      - Grid spacing (assumed equal in both x and z directions).
%
% Output:
%   T - Travel time field (same size as v), where T(source) = 0.
%
% The algorithm solves |∇T| = 1/v with upwind finite differences.
%
% Author: ChatGPT example

[nRows, nCols] = size(v);
T = inf(nRows, nCols);       % Initialize travel times to infinity.
state = 2*ones(nRows, nCols);  % State: 0 = Known, 1 = Trial, 2 = Far

% Set source as known with T = 0.
T(source(1), source(2)) = 0;
state(source(1), source(2)) = 0;

% Initialize neighbors of source as trial.
nbrs = getNeighbors(source, nRows, nCols);
for k = 1:size(nbrs,1)
    i = nbrs(k,1);
    j = nbrs(k,2);
    if state(i,j) == 2  % if Far
        T(i,j) = updateT(T, v, i, j, h);
        state(i,j) = 1; % mark as Trial
    end
end

% Main loop: process trial points until none remain.
while true
    % Find the trial point with the smallest T value.
    trialIdx = find(state == 1);
    if isempty(trialIdx)
        break;
    end
    [~, idx] = min(T(trialIdx));
    linIdx = trialIdx(idx);
    [iMin, jMin] = ind2sub([nRows, nCols], linIdx);
    
    % Mark the selected trial point as Known.
    state(iMin, jMin) = 0;
    
    % Update the neighbors of this point.
    nbrs = getNeighbors([iMin, jMin], nRows, nCols);
    for k = 1:size(nbrs,1)
        i = nbrs(k,1);
        j = nbrs(k,2);
        if state(i,j) ~= 0   % if not already Known
            T_new = updateT(T, v, i, j, h);
            if T_new < T(i,j)
                T(i,j) = T_new;
                state(i,j) = 1;  % mark as Trial
            end
        end
    end
end

end

%% Helper function: getNeighbors
function nbrs = getNeighbors(idx, nRows, nCols)
% getNeighbors returns the 4-connected neighbors of the grid point idx = [i,j].
i = idx(1); j = idx(2);
nbrs = [];
if i > 1
    nbrs(end+1,:) = [i-1, j];
end
if i < nRows
    nbrs(end+1,:) = [i+1, j];
end
if j > 1
    nbrs(end+1,:) = [i, j-1];
end
if j < nCols
    nbrs(end+1,:) = [i, j+1];
end
end

%% Helper function: updateT
function T_val = updateT(T, v, i, j, h)
% updateT computes an updated travel time at grid point (i,j) using the upwind scheme.
% It uses the already computed (Known) neighbors in the four cardinal directions.
%
% The local update solves:
%   (T - T_x)^2/h^2 + (T - T_z)^2/h^2 = (1/v(i,j))^2
%
% For simplicity, we assume dx = dz = h.
%
% If only one neighbor is known (finite), the update is simply:
%   T = T_neighbor + h*(1/v(i,j)).

s_val = 1 / v(i,j);  % local slowness.
[nRows, nCols] = size(T);

% Gather the minimum T from the vertical (i-direction) neighbors.
T_vert = inf;
if i > 1
    T_vert = min(T_vert, T(i-1,j));
end
if i < nRows
    T_vert = min(T_vert, T(i+1,j));
end

% Gather the minimum T from the horizontal (j-direction) neighbors.
T_horiz = inf;
if j > 1
    T_horiz = min(T_horiz, T(i,j-1));
end
if j < nCols
    T_horiz = min(T_horiz, T(i,j+1));
end

% Use the available (finite) neighbor values.
if isinf(T_vert) && isinf(T_horiz)
    T_val = inf;
    return;
elseif isinf(T_vert)
    T_val = T_horiz + h * s_val;
    return;
elseif isinf(T_horiz)
    T_val = T_vert + h * s_val;
    return;
end

% Order the two neighbor times.
t1 = min(T_vert, T_horiz);
t2 = max(T_vert, T_horiz);

% Standard update: if the difference is large, a one-sided update is used.
if (abs(t2 - t1)) >= h * s_val
    T_val = t1 + h * s_val;
else
    % Otherwise, solve the quadratic:
    %   (T - t1)^2 + (T - t2)^2 = (h * s_val)^2
    T_val = (t1 + t2 + sqrt(2*(h*s_val)^2 - (t2 - t1)^2)) / 2;
end

end
