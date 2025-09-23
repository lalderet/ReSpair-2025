function T = simpleFastMarching3D(v, source, h)
% simpleFastMarching3D computes the travel time field in a 3D domain using a
% basic Fast Marching method.
%
% Inputs:
%   v      - 3D velocity model (nRows x nCols x nSlices), e.g., in m/s.
%   source - A three-element vector [i, j, k] specifying the grid index of the source.
%   h      - Grid spacing (assumed equal in x, y, and z directions).
%
% Output:
%   T - 3D travel time field (same size as v), with T(source)=0.
%
% The algorithm solves |∇T| = 1/v using upwind finite differences and a
% 6-neighbor (face-connected) scheme.
%
% Note: This is a simple, unoptimized implementation intended for exploration.

% Get grid dimensions
[nRows, nCols, nSlices] = size(v);

% Initialize travel time field to infinity.
T = inf(nRows, nCols, nSlices);

% State flag: 0 = Known, 1 = Trial, 2 = Far.
state = 2 * ones(nRows, nCols, nSlices);

% Set source as Known with T=0.
T(source(1), source(2), source(3)) = 0;
state(source(1), source(2), source(3)) = 0;

% Initialize neighbors of the source as Trial.
nbrs = getNeighbors3D(source, nRows, nCols, nSlices);
for idx = 1:size(nbrs,1)
    i = nbrs(idx,1);
    j = nbrs(idx,2);
    k = nbrs(idx,3);
    if state(i,j,k) == 2  % if Far
        T(i,j,k) = updateT3D(T, v, i, j, k, h);
        state(i,j,k) = 1; % mark as Trial
    end
end

% Main loop: Process Trial points until none remain.
while true
    % Find all Trial points.
    trialMask = (state == 1);
    if ~any(trialMask(:))
        break;
    end
    % Find the Trial point with the smallest T.
    trialIndices = find(trialMask);
    [~, minIdx] = min(T(trialIndices));
    linIdx = trialIndices(minIdx);
    [iMin, jMin, kMin] = ind2sub([nRows, nCols, nSlices], linIdx);
    
    % Mark the selected Trial point as Known.
    state(iMin, jMin, kMin) = 0;
    
    % Update the 6-connected neighbors of this point.
    nbrs = getNeighbors3D([iMin, jMin, kMin], nRows, nCols, nSlices);
    for idx = 1:size(nbrs,1)
        i = nbrs(idx,1);
        j = nbrs(idx,2);
        k = nbrs(idx,3);
        if state(i,j,k) ~= 0   % if not already Known
            T_new = updateT3D(T, v, i, j, k, h);
            if T_new < T(i,j,k)
                T(i,j,k) = T_new;
                state(i,j,k) = 1;  % mark as Trial
            end
        end
    end
end

end

%% Helper Function: getNeighbors3D
function nbrs = getNeighbors3D(idx, nRows, nCols, nSlices)
% getNeighbors3D returns the 6-connected neighbors of a grid point idx = [i, j, k].
i = idx(1); j = idx(2); k = idx(3);
nbrs = [];

if i > 1
    nbrs(end+1,:) = [i-1, j, k];
end
if i < nRows
    nbrs(end+1,:) = [i+1, j, k];
end
if j > 1
    nbrs(end+1,:) = [i, j-1, k];
end
if j < nCols
    nbrs(end+1,:) = [i, j+1, k];
end
if k > 1
    nbrs(end+1,:) = [i, j, k-1];
end
if k < nSlices
    nbrs(end+1,:) = [i, j, k+1];
end
end

%% Helper Function: updateT3D
function T_val = updateT3D(T, v, i, j, k, h)
% updateT3D computes an updated travel time at grid point (i,j,k) using the
% upwind scheme in 3D.
%
% It gathers the smallest travel times from the 6 neighboring grid points (if known)
% along each coordinate direction, then performs a local update to solve:
%   (T - T_x)^2 + (T - T_y)^2 + (T - T_z)^2 = (h * s)^2
% where s = 1/v(i,j,k) is the local slowness.
%
% The update is performed progressively using 1, 2, or 3 neighbors.
%
% If no neighbor is known (finite), T_val remains infinity.

s = 1 / v(i,j,k);  % local slowness

% Get known neighbor values (using the minimal value from each axis if available).
Tx = inf; Ty = inf; Tz = inf;
[nRows, nCols, nSlices] = size(T);

% For the x-direction neighbors.
if i > 1
    Tx = min(Tx, T(i-1,j,k));
end
if i < nRows
    Tx = min(Tx, T(i+1,j,k));
end

% For the y-direction neighbors.
if j > 1
    Ty = min(Ty, T(i,j-1,k));
end
if j < nCols
    Ty = min(Ty, T(i,j+1,k));
end

% For the z-direction neighbors.
if k > 1
    Tz = min(Tz, T(i,j,k-1));
end
if k < nSlices
    Tz = min(Tz, T(i,j,k+1));
end

% Gather finite neighbor times.
vals = [];
if ~isinf(Tx), vals(end+1) = Tx; end
if ~isinf(Ty), vals(end+1) = Ty; end
if ~isinf(Tz), vals(end+1) = Tz; end

if isempty(vals)
    T_val = inf;
    return;
end

% Sort neighbor values in ascending order.
vals = sort(vals);
n = length(vals);

% Progressive update:
% 1. Use one neighbor update.
Ttemp = vals(1) + h * s;
if n == 1
    T_val = Ttemp;
    return;
end

% 2. Try using two neighbors.
if Ttemp > vals(2)
    % Solve (T - vals(1))^2 + (T - vals(2))^2 = (h*s)^2.
    disc = 2*(h*s)^2 - (vals(2) - vals(1))^2;
    if disc < 0
        % Fall back to one-neighbor update if the discriminant is negative.
        T_val = Ttemp;
        return;
    end
    Ttemp = (vals(1) + vals(2) + sqrt(disc)) / 2;
end

if n == 2
    T_val = Ttemp;
    return;
end

% 3. Try using three neighbors.
if Ttemp > vals(3)
    % Solve (T - vals(1))^2 + (T - vals(2))^2 + (T - vals(3))^2 = (h*s)^2.
    % The quadratic form is:
    %   3*T^2 - 2*(vals(1)+vals(2)+vals(3))*T + (vals(1)^2+vals(2)^2+vals(3)^2) - (h*s)^2 = 0.
    sumVals = vals(1) + vals(2) + vals(3);
    a_coeff = 3;
    b_coeff = -2 * sumVals;
    c_coeff = vals(1)^2 + vals(2)^2 + vals(3)^2 - (h*s)^2;
    disc = b_coeff^2 - 4 * a_coeff * c_coeff;
    if disc < 0
        % If negative, fall back to two-neighbor update.
        T_val = Ttemp;
        return;
    end
    Ttemp = (-b_coeff + sqrt(disc)) / (2 * a_coeff);
end

T_val = Ttemp;
end
