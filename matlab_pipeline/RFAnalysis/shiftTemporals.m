
%Shifts each temporal trace by its respective delta such that
%no trace ends up with any padding
% temps = nN x nT (nT < ~100-2*max(deltas))
% deltas = nT 
% shifts = nN x nT'
function shifted = shiftTemporals(temps, deltas)

nN = size(temps,1);
nT = size(temps,2);

min_t = min(deltas);
max_t = max(deltas);

temps_shifted = zeros(nN, 200);
for idx = 1:nN
    temps_shifted(idx, 100+deltas(idx):100+deltas(idx)+nT-1) = temps(idx,:);
end


shifted = temps_shifted(:,100+max_t:100+nT-1+min_t);

end