clear

%% Define Domain and Grid Parameters




xmin = -5000;       xmax = 5000;    % in meters
ymin = -5000;       ymax = 5000;    % in meters
zmin = 0;           zmax = 5000;    % in meters
h = 1000;                     % grid spacing in meters

% Create coordinate vectors.
x = xmin:h:xmax;
y = ymin:h:ymax;
z = zmin:h:zmax;
nx = numel(x);
ny = numel(y);
nz = numel(z);

%% Define a Simple Horizontally Layered Velocity Model
% For example, velocity increases with depth.
v = zeros(nx, ny, nz);
rng(6)
verr = 0.05*randn(1,ceil(max(z(:))/500))
for k = 1:nz
    % Here, we assume velocity (in m/s) is a function of depth z.
    v(:,:,k) = 2000 + 0.5 * 500*floor(z(k)/500) * (1 + 0*verr(ceil(eps+z(k)/500)));  
end
numStations = 7;  % for example
F_interpT = cell(numStations, 1);
%% Define the Station Location
% (We assume the station is on the surface, z = 0.)
stations_phys = zeros(numStations,1)
station_phys(1,:) = [0, 100, 0];  % [x, y, z] in meters
station_phys(2,:) = [0, 4500, 0];  % [x, y, z] in meters
station_phys(3,:) = [-4500, 3000, 0];  % [x, y, z] in meters
station_phys(4,:) = [1000, -3500, 0];  % [x, y, z] in meters
station_phys(5,:) = [-4500, -3500, 0];  % [x, y, z] in meters
station_phys(6,:) = [-500, 550, 0];  % [x, y, z] in meters
station_phys(7,:) = [4500, 550, 0];  % [x, y, z] in meters
save('station_phys','station_phys')
% Convert physical coordinates to grid indices.
% (Assuming x(1)=xmin, y(1)=ymin, z(1)=zmin)

for i = 1:numStations
station_idx(i,:) = [ round((station_phys(i,1)-xmin)/h) + 1, ...
                round((station_phys(i,2)-ymin)/h) + 1, ...
                round((station_phys(i,3)-zmin)/h) + 1 ];


%% Compute the Travel-Time Field with the Station as the Source
% Because of reciprocity, travel times computed from the station to any point
% equal the travel times from any point (as source) to the station.
T = simpleFastMarching3D(v, station_idx(i,:) , h);


%% Create an Interpolation Function for Arbitrary Source Locations
% We use MATLAB's griddedInterpolant so that we can evaluate travel time at any
% [x, y, z] coordinate within our domain.
F_interp{i} = griddedInterpolant({x, y, z}, T, 'linear', 'none');
end
% Now, F_interp is a function handle that accepts physical coordinates.
% For example, to obtain the travel time from a source at (x,y,z) to the station:
%
%   tt = F_interp(x_source, y_source, z_source);
%
% Because of reciprocity, this is exactly the travel time from that source to the station.

%% Example: Evaluate the Travel Time for a Given Source Location
source_phys = [1000, 1500, 500];  % [x, y, z] in meters
tt = F_interp{1}(source_phys(1), source_phys(2), source_phys(3));
fprintf('Travel time from source at [%g, %g, %g] to station at [%g, %g, %g]: %g seconds\n',...
    source_phys, station_phys(1,:), tt);
save('F_interp','F_interp')
% %% (Optional) Visualize a Horizontal Slice of the Travel-Time Field
% slice_y = round(ny/2);  % mid-depth slice.
% figure;
% imagesc(x, z, squeeze(T(:,slice_y,:))');
% set(gca, 'YDir', 'normal');
% colorbar;
% title(sprintf('Travel Time Field at y = %g m', y(slice_y)));
% xlabel('x (m)');
% ylabel('z (m)');
% 
% daspect([1 1 1])
