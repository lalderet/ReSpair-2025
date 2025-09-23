clear
%P wave
%% Define Domain and Grid Parameters

load("process_input/stationxyz.mat")
load("inputs/vm.txt")

xEx = max(abs(stationxyz(:,1)));
yEx = max(abs(stationxyz(:,2)));

% 1) Compute all pairwise distances (in a vector)
d = pdist(stationxyz(:,1:2));    

% 2) Minimum distance
minDist = min(d);

% 3) Most common distance
%    Find unique distances and their counts
medDist = median(d);

xmin = -xEx;       xmax = xEx;    % in meters
ymin = -yEx;       ymax = yEx;    % in meters
zmin = 1000*vm(1,1);           zmax = 1000*vm(end,1);    % in meters
h = max([0.25*minDist 150]);                     % grid spacing in meters
%updated to 150
rmax = 1*sqrt(xmax^2 + ymax^2);

% Create coordinate vectors.
r =  0:h:rmax;
%y = ymin:h:ymax;
z = zmin:h:zmax;

nr = numel(r);
nz = numel(z);

%% Define a Simple Horizontally Layered Velocity Model
% For example, velocity increases with depth.
v = zeros(nr, nz);

numStations = length(stationxyz(:,1));  % for example
F_interpT = cell(numStations, 1);
%% Define the Station Location
% (We assume the station is on the surface, z = 0.)
station_phys = stationxyz;
% Convert physical coordinates to grid indices.
% (Assuming x(1)=xmin, y(1)=ymin, z(1)=zmin)

for i = 1:numStations
i/numStations

z = zmin:h:zmax;

dz = z-stationxyz(i,3);
[mindiffr, iminr] = min(abs(r));
[mindiffz, iminz] = min(abs(dz));

z = z  -  dz(iminz);

for k = 1:nz
    % Here, we assume velocity (in m/s) is a function of depth z.
    v(:,k) = interp1(vm(:,1)*1000,vm(:,2)*1000,z(k),'linear',vm(1,2)*1000);  
end

station_idx(i,:) = [ iminr, iminz];

%station_idx(i,:) = [ round((station_phys(i,1)-xmin)/h) + 1, ...
%                round((station_phys(i,2)-ymin)/h) + 1, ...
%                round((station_phys(i,3)-zmin)/h) + 1 ];

%% Compute the Travel-Time Field with the Station as the Source
% Because of reciprocity, travel times computed from the station to any point
% equal the travel times from any point (as source) to the station.
tic
T = simpleFastMarching(v, station_idx(i,:) , h);
toc

%% Create an Interpolation Function for Arbitrary Source Locations
% We use MATLAB's griddedInterpolant so that we can evaluate travel time at any
% [x, y, z] coordinate within our domain.
F_interP{i} = griddedInterpolant({r, z}, T, 'spline', 'none');

end
% Now, F_interp is a function handle that accepts physical coordinates.
% For example, to obtain the travel time from a source at (x,y,z) to the station:
save('lookuptable/F_interP','F_interP')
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
