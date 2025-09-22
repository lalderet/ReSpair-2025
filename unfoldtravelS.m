function Tvals = unfoldtravelS(FP,FS,x,y,z,NM,stationxyz)
    N = length(NM(:,1));
    Tvals = zeros(1,N);
    for n = 1:N
        if NM(n,2) == 1    
        Tvals(1,n) = FP{NM(n,1)}(sqrt((x-stationxyz(NM(n,1),1)).^2 + (y-stationxyz(NM(n,1),2)).^2), z);
        elseif NM(n,2) == 2 
        Tvals(1,n) = FS{NM(n,1)}(sqrt((x-stationxyz(NM(n,1),1)).^2 + (y-stationxyz(NM(n,1),2)).^2), z);
        else
        error('P and S indexing wrong in unfolding')
        end
    end
end
