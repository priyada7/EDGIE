function [onRoad_f, atWork_f, atHome_f, atGrocery_f, atErrands_f] = ...
    perturbScheduleCircshift(onRoad, atWork, atHome, atGrocery, atErrands)

[K, n2] = size(onRoad);

onRoad_f    = false(K,n2);
atWork_f    = false(K,n2);
atHome_f    = false(K,n2);
atGrocery_f = false(K,n2);
atErrands_f = false(K,n2);

shifts = randi([0,0], 1, n2);   % one random shift per EV: -1, 0, or +1

for i = 1:n2
    s = shifts(i);
    onRoad_f(:,i)    = circshift(onRoad(:,i),    s);
    atWork_f(:,i)    = circshift(atWork(:,i),    s);
    atHome_f(:,i)     = circshift(atHome(:,i),   s);
    atGrocery_f(:,i)  = circshift(atGrocery(:,i), s);
    atErrands_f(:,i)  = circshift(atErrands(:,i), s);
end

end