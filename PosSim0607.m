function [x_pos,y_pos,x_all,y_all,layer_pos,layer_all,idx_pos] = PosSim0607(obj)

    x = obj.X;
    y = obj.Y;
    w_mis = obj.Wmis;
    w_pos = obj.Wpos;

    [x_all,y_all] = VabCmb(x,y);

    layer_all = [];
    idx_all = [];

    for k = 1:numel(y)
        y_2d = reshape(y{k}, size(y{k},1), []);
        nk = size(y_2d,2);

        layer_all = [layer_all, k * ones(1,nk)];
        idx_all = [idx_all, 1:nk];
    end

    [w_mis_flt,w_pos_flt] = VabCmb(w_mis,w_pos);
    w_pos_mis = w_mis_flt + w_pos_flt;

    Npos = round(exp( ...
        2*logsum(w_pos_mis,"all") - logsum(2*w_pos_mis,"all") ...
    ));

    Nall = size(y_all,2);

    w_pos_mis_norm = exp(w_pos_mis - max(w_pos_mis,[],"all"));

    ind_pos = randsample(1:Nall,Npos,true,w_pos_mis_norm);

    x_pos = x_all(:,ind_pos);
    y_pos = y_all(:,ind_pos);

    layer_pos = layer_all(ind_pos);
    idx_pos = idx_all(ind_pos);

end