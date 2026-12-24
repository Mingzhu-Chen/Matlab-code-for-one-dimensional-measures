function [xint,Ltotal,Wtotal, ...
          L_grid,X_grid,W_grid,pW_grid, ...
          layer_grid,idx_grid] = ...
          xandl_SeMIS0607(out_mis,layer_pos,idx_pos)

% ==============================================================
% Fast SeMIS reconstruction of X(L), W=-logX and p_W(W)
%
% INPUT
%   out_mis   : output of MIS(out_sm)
%   layer_pos : posterior sample source stage from PosSim0607
%   idx_pos   : posterior sample source index from PosSim0607
%
% OUTPUT
%
% Posterior samples:
%   xint      : X corresponding to each posterior sample
%   Ltotal    : posterior log-likelihood corresponding to each sample
%   Wtotal    : W=-log(X) corresponding to each posterior sample
%
% Full SeMIS likelihood-volume curve:
%   L_grid    : target log-likelihood of all SeMIS samples, sorted
%   X_grid    : cumulative prior volume
%   W_grid    : -log(X_grid)
%   pW_grid   : p_W(W) = L(X)*X/Z
%
% Tracking:
%   layer_grid : original SeMIS stage of each sorted sample
%   idx_grid   : original index inside that stage
%
%
% BASIC IDEA
%
% For proposal i:
%
%       q_i(theta)
%       = exp(logLi_i + logPrior - C_i)
%
% Therefore:
%
%       prior/q_i
%       = exp(C_i - logLi_i)
%
% Including the balance heuristic weight alpha_i:
%
%       dX_ij
%       = alpha_i(theta_ij)
%         * prior(theta_ij)/q_i(theta_ij)
%         / N_i
%
% Hence:
%
%       log dX_ij
%       = log(alpha_i)
%         + C_i
%         - logLi_i
%         - log(N_i)
%
% All samples are then globally sorted by TARGET log-likelihood.
% Cumulative weighted mass gives empirical X(L).
%
% ==============================================================


%% ============================================================
% 1. Read SeMIS quantities
% =============================================================

Y    = out_mis.Y;
Wmis = out_mis.Wmis;
C    = out_mis.C;

Nite = numel(Y);

if numel(Wmis) ~= Nite
    error('Number of Wmis cells does not match number of Y cells.');
end

if numel(C) < Nite
    error('C does not contain enough proposal normalization constants.');
end


%% ============================================================
% 2. Preallocate cell arrays
% =============================================================

L_cell     = cell(1,Nite);
logw_cell  = cell(1,Nite);
layer_cell = cell(1,Nite);
idx_cell   = cell(1,Nite);


%% ============================================================
% 3. Compute prior-volume contribution for every SeMIS sample
% =============================================================

for i = 1:Nite

    Yi = reshape(Y{i},size(Y{i},1),[]);

    % ----------------------------------------------------------
    % SeMIS layout assumed from your current implementation:
    %
    % row 1 : intermediate log-likelihood logLi_i(theta)
    % row 2 : proposal prior-related density
    % row 3 : target log-likelihood
    % row 4 : target prior density
    % ----------------------------------------------------------

    logLi = Yi(1,:);
    logL  = Yi(3,:);

    Ni = numel(logL);

    % log balance-heuristic weights
    logAlpha = Wmis{i};
    logAlpha = logAlpha(:)';

    if numel(logAlpha) ~= Ni
        error(['Size mismatch at SeMIS stage %d: ', ...
               'numel(Wmis{%d}) ~= number of samples.'],i,i);
    end

    % ----------------------------------------------------------
    % Each sample contribution to prior volume
    %
    % log(dX)
    % = log(alpha_i) + C_i - logLi_i - log(N_i)
    % ----------------------------------------------------------

    logw = ...
        logAlpha ...
        + C(i) ...
        - logLi ...
        - log(Ni);

    % Keep finite target likelihood and finite weight
    valid = isfinite(logL) & isfinite(logw);

    L_cell{i} = logL(valid);

    logw_cell{i} = logw(valid);

    layer_cell{i} = ...
        i * ones(1,sum(valid));

    idx0 = 1:Ni;
    idx_cell{i} = idx0(valid);

end


%% ============================================================
% 4. Combine all SeMIS samples
% =============================================================

L_all     = [L_cell{:}];
logw_all  = [logw_cell{:}];
layer_all = [layer_cell{:}];
idx_all   = [idx_cell{:}];

Nall = numel(L_all);

if Nall == 0
    error('No valid SeMIS samples available for X(L) reconstruction.');
end


%% ============================================================
% 5. Global sort by TARGET log-likelihood
%
% We sort from HIGH likelihood to LOW likelihood.
%
% Then cumulative weight gives:
%
%       X(r) = P_prior(logL >= r)
% =============================================================

[L_desc,ord] = sort(L_all,'descend');

logw_desc  = logw_all(ord);
layer_desc = layer_all(ord);
idx_desc   = idx_all(ord);


%% ============================================================
% 6. Stable cumulative sum of prior-volume weights
%
% Direct exp(logw) can under/overflow.
% Scale by maximum log weight first.
% =============================================================

logw_max = max(logw_desc);

w_scaled = exp(logw_desc - logw_max);

cum_scaled = cumsum(w_scaled);

logX_desc = log(cum_scaled) + logw_max;

X_desc = exp(logX_desc);

W_desc = -logX_desc;


%% ============================================================
% 7. Store the sorted full curve
%
% For plotting it is more natural to use increasing likelihood:
%
% low L  --> high L
%
% Then:
% X decreases
% W increases
% =============================================================

L_grid     = fliplr(L_desc);
X_grid     = fliplr(X_desc);
W_grid     = fliplr(W_desc);

layer_grid = fliplr(layer_desc);
idx_grid   = fliplr(idx_desc);


%% ============================================================
% 8. Compute p_W(W)
%
%       p_W(W) = L(X) * X / Z
%
% Since L_grid contains log-likelihood:
%
%       log p_W = logL + logX - logZ
%
% and logX = -W
% =============================================================

logZ = out_mis.Z;

logX_grid = log(X_grid);

logpW_grid = ...
    L_grid ...
    + logX_grid ...
    - logZ;

pW_grid = exp(logpW_grid);


%% ============================================================
% 9. Build lookup table:
%
%       (stage,index) --> position in globally sorted array
%
% This lets us locate posterior samples EXACTLY.
% No interpolation.
% =============================================================

maxN = 0;

for i = 1:Nite

    Yi = reshape(Y{i},size(Y{i},1),[]);
    maxN = max(maxN,size(Yi,2));

end

% Use cell lookup because stages may have different lengths
pos_lookup = cell(1,Nite);

for i = 1:Nite

    Yi = reshape(Y{i},size(Y{i},1),[]);
    Ni = size(Yi,2);

    pos_lookup{i} = nan(1,Ni);

end


%% ============================================================
% 10. Fill lookup
%
% IMPORTANT:
% L_grid is reversed relative to descending order.
%
% We use the final increasing-order grid directly.
% =============================================================

for j = 1:Nall

    i   = layer_grid(j);
    idx = idx_grid(j);

    pos_lookup{i}(idx) = j;

end


%% ============================================================
% 11. Extract X, W, L for posterior samples
%
% Exact localization using:
%
%       layer_pos(j)
%       idx_pos(j)
%
% This is analogous to your old xandl0607.
% =============================================================

Npos = numel(layer_pos);

if numel(idx_pos) ~= Npos
    error('layer_pos and idx_pos must have the same length.');
end

xint   = nan(1,Npos);
Ltotal = nan(1,Npos);
Wtotal = nan(1,Npos);


for j = 1:Npos

    i   = layer_pos(j);
    idx = idx_pos(j);

    if i < 1 || i > Nite
        error('Invalid layer_pos(%d) = %d.',j,i);
    end

    if idx < 1 || idx > numel(pos_lookup{i})
        error('Invalid idx_pos(%d) = %d for stage %d.',j,idx,i);
    end

    pos = pos_lookup{i}(idx);

    if isnan(pos)

        % This can happen only if that original sample was excluded
        % because likelihood or weight was non-finite.

        continue

    end

    xint(j)   = X_grid(pos);
    Ltotal(j) = L_grid(pos);
    Wtotal(j) = W_grid(pos);

end


%% ============================================================
% 12. Diagnostics
% =============================================================

fprintf('\n');
fprintf('====================================================\n');
fprintf(' SeMIS likelihood-volume reconstruction\n');
fprintf('====================================================\n');

fprintf('Number of SeMIS stages             = %d\n',Nite);

fprintf('Total valid SeMIS samples          = %d\n',Nall);

fprintf('Posterior samples                  = %d\n',Npos);

fprintf('Mapped posterior samples           = %d\n', ...
    sum(isfinite(Wtotal)));

fprintf('Mapped posterior percentage        = %.4f %%\n', ...
    100*mean(isfinite(Wtotal)));

fprintf('Estimated total prior volume       = %.8f\n', ...
    X_grid(1));

fprintf('Maximum reconstructed W            = %.8f\n', ...
    max(W_grid(isfinite(W_grid))));

fprintf('Minimum reconstructed W            = %.8f\n', ...
    min(W_grid(isfinite(W_grid))));

fprintf('Integral pW dW                     = %.8f\n', ...
    trapz(W_grid,pW_grid));

fprintf('====================================================\n\n');

end