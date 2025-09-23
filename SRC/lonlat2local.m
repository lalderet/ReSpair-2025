function xy=lonlat2local(ll,origin)
%LONLAT2LOCAL converts from longitude and latitude to local coordinates
%   XY=LONLAT2LOCAL(LONLAT,ORIGIN) 
%   LONLAT is Nx2 matrix of [longitude,latitude] in degrees. 
%   ORIGIN is 1x2 [longitude,latitude].
%   XY is Nx2 matrix of distances relative to ORIGIN in kilometres.
%
%
%-------------------------------------------------------------
%   Sep 2008 Andy Hooper
%   Adapted from original code of Peter Cervelli		
%-------------------------------------------------------------
if nargin<2
    help lonlat2local
    error ('Not enough inputes')
end

llh=ll';

%Set ellipsoid constants (WGS84)

   a=6378137.0;
   e=0.08209443794970;

%Convert to radians

   llh=llh*pi/180;
   origin=origin*pi/180;

%Do the projection

   z=llh(2,:)~=0;

   dlambda=llh(1,z)-origin(1);

   M=a*((1-e^2/4-3*e^4/64-5*e^6/256)*llh(2,z) - ...
        (3*e^2/8+3*e^4/32+45*e^6/1024)*sin(2*llh(2,z)) + ...
        (15*e^4/256 +45*e^6/1024)*sin(4*llh(2,z)) - ...
        (35*e^6/3072)*sin(6*llh(2,z)));

   M0=a*((1-e^2/4-3*e^4/64-5*e^6/256)*origin(2) - ...
        (3*e^2/8+3*e^4/32+45*e^6/1024)*sin(2*origin(2)) + ...
        (15*e^4/256 +45*e^6/1024)*sin(4*origin(2)) - ...
        (35*e^6/3072)*sin(6*origin(2)));
   
   N=a./sqrt(1-e^2*sin(llh(2,z)).^2);
   E=dlambda.*sin(llh(2,z));

   xy(1,z)=N.*cot(llh(2,z)).*sin(E);
   xy(2,z)=M-M0+N.*cot(llh(2,z)).*(1-cos(E));

%Handle special case of latitude = 0

   xy(1,~z)=a*dlambda(~z);
   xy(2,~z)=-M0;

%xy=xy';
%Distance in km
xy=xy'/1000.;
