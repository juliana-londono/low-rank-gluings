% script to simulate the dynamics of a low-rank gluing and components

close all
clear all
print_flag = 0; % do not print native fp

current_seed = 390825;
rng(current_seed);

% --- define graphs ---

% 3-cycle + single node
cycle_fp = [0 0 1 0;
    1 0 0 0;
    0 1 0 0;
    0 0 0 0];

% tadpole (3-cycle with a tail)
tadpole = [0 0 1 0;
    1 0 0 0;
    0 1 0 0;
    1 0 0 0];

%  2-clique + single node
clique  = [0 1 0;
    1 0 0;
    0 0 0];

sA_cell = {cycle_fp, tadpole, clique};

% glued network: all-to-all bidirectional connections between components
sA = make_clique_union(sA_cell); 
n = size(sA, 1);

% --- connectivity matrix ---
% random values between center - half_spread and center + half_spread as
% follows: if sA(i,j)==1 then W(i,j)>-1 (weak inhibition)
%          if sA(i,j)==0 then W(i,j)<-1 (strong inhibition)
center = -1; 
spread = 1.5;
half_spread = spread/2;

W = zeros(n, n);
block_sizes = cellfun(@(G) size(G, 1), sA_cell);
boundaries = [0, cumsum(block_sizes)]; 

% for each component
for j = 1:numel(sA_cell)
    idx_range = (boundaries(j)+1):boundaries(j+1);

    % --- fill in diagonal block ---
    sA_block = sA(idx_range, idx_range);
    %random numbers above and below -1
    W_pos = center + (rand(length(idx_range)) * half_spread);
    W_neg = center - (rand(length(idx_range)) * half_spread);
    W_local = zeros(length(idx_range));
    % apply sA mask to decide which entries take above and below -1 values
    W_local(sA_block == 1) = W_pos(sA_block == 1);
    W_local(sA_block == 0) = W_neg(sA_block == 0);
    W(idx_range, idx_range) = W_local;

    % --- fill-in global outgoing connections ---
    other_rows = setdiff(1:n, idx_range);

    % generate a single gamma row vector for this components's columns
    gamma_vec = center + (half_spread .* rand(1, length(idx_range)));

    % apply to all rows except the diagonal block
    % this makes every column in this off-diag strip a constant vector
    W(other_rows, idx_range) = ones(length(other_rows), 1) * gamma_vec;
end

% --- force diagonal == 0 ---
W(logical(eye(n))) = 0;

%% solve ODEs (data generation block)

% simulation params
T = 70; % simulation time
b = ones(n, 1); % external input

% --- component fixed points and dynamics ---
for i = 1:numel(sA_cell)
    idx_range = (boundaries(i)+1):boundaries(i+1);
    n_comp = numel(idx_range); % no. of nodes in this component
    
    % local connectivity 
    W_comp = W(idx_range, idx_range);
    sA_comp = sA(idx_range, idx_range);
    b_comp = b(idx_range);

    % fps
    FPstruct = W2FP(W_comp, b_comp,print_flag);
    numFP = size(FPstruct.corefixpts, 1);

    fprintf('fixed points for component %d:\n', i);

    fp_parts = cellfun(@(f) ['{', strjoin(arrayfun(@num2str, idx_range(f), 'UniformOutput', false), ','), '}'], ...
        FPstruct.FP, 'UniformOutput', false);
    fprintf('FP(W_%d,b) = {%s}\n', i, strjoin(fp_parts, ', '));

    % print actual values
    for f = 1:size(FPstruct.fixpts, 1)
        val_str = num2str(FPstruct.fixpts(f, :), ' %.4f');
        fprintf('  support {%s} supports the fixed point [%s ]\n', ...
            strjoin(arrayfun(@num2str, idx_range(FPstruct.FP{f}), 'UniformOutput', false), ','), ...
            val_str);
    end
    fprintf('\n');

    % find attractors
    for j = 1:numFP
        % small perturbation around (unstable) fixed point
        X0 = FPstruct.corefixpts(j,:)' + 0.1*rand(n_comp,1);
        soln = threshlin_ode(W_comp,b_comp,T,X0);
        % save point in attractor as initial condition for plotting
        X0_cell{i,j} = soln.X(end,:)';
    end
end

% --- glued network ---

% fps
fprintf('fixed points for full network:\n');
FPstruct_full = W2FP(W, b,print_flag);
numFP_full = size(FPstruct_full.corefixpts, 1);

fp_parts = cell(1, length(FPstruct_full.FP));
for f = 1:length(FPstruct_full.FP)
    global_supp = FPstruct_full.FP{f}; % Already global for full W
    fp_parts{f} = ['{', strjoin(arrayfun(@num2str, global_supp, 'UniformOutput', false), ','), '}'];
end
fprintf('FP(W,b) = {%s}\n\n', strjoin(fp_parts, ', '));

for f = 1:size(FPstruct_full.fixpts, 1)
    % This prints all n neurons in the full network
    val_str = num2str(FPstruct_full.fixpts(f, :), ' %.4f');
    fprintf('  {%s} supports the fixed point [%s ]\n', ...
        strjoin(arrayfun(@num2str, FPstruct_full.FP{f}, 'UniformOutput', false), ','), ...
        val_str);
end
fprintf('\n');

% attractors
i = numel(sA_cell)+1;
for j = 1:numFP_full
    X0 = FPstruct_full.corefixpts(j,:)' + 0.1*rand(n,1);
    soln = threshlin_ode(W,b,T,X0);
    % save point in attractor as initial condition for plotting
    X0_cell{i,j} = soln.X(end,:)';
end

fprintf('--- RAN WITH SEED: %d ---\n\n', current_seed);

%% plotting

base_colors = lines(7);
extra_colors = [
    0.90, 0.40, 0.60; % 8. pink
    0.00, 0.60, 0.60; % 9. teal
    0.60, 0.60, 0.20; % 10. olive green
    0.40, 0.40, 0.40  % 11. gray
    ];
colors = [base_colors; extra_colors];

% shared limits for W colormaps
shared_clims = [center - spread/2, center + spread/2];

% --- components ---
for i = 1:numel(sA_cell)

    idx_range = (boundaries(i)+1):boundaries(i+1);
    n_comp = numel(idx_range);

    W_comp = W(idx_range, idx_range);
    sA_comp = sA(idx_range, idx_range);
    colors_comp = colors(idx_range, :);
    b_comp = b(idx_range);

    figure('Name', sprintf('component %d', i), 'Color', 'w');
    t = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'tight');

    % plot graph
    nexttile(1)
    plot_graph(sA_comp, colors_comp);
    title(sprintf('G_{%d}(W_{%d} > -1)', i, i))

    % plot attractor 1
    nexttile(2);
    j = 1;
    soln = threshlin_ode(W_comp,b_comp,T,X0_cell{i,j});
    plot_ratecurves(soln.X, soln.time, colors_comp);
    axis tight
    ylim = get(gca, 'YLim');
    set(gca, 'YLim', [ylim(1), ylim(2)*1.2]);
    title(sprintf('attractor {%s}', ...
        strjoin(arrayfun(@num2str, idx_range(FPstruct.coreFP{j}), ...
        'UniformOutput', false), ',')))


    % plot W
    axM = nexttile(3);
    imagesc(axM, W_comp);
    colormap(axM, redblue_brewer());
    clim(axM, shared_clims);
    xticks(axM, 1:n_comp); xticklabels(axM, idx_range);
    yticks(axM, 1:n_comp); yticklabels(axM, idx_range);
    axis(axM,'square'); colorbar(axM);
    title(sprintf('W_{%d}', i))
    
    % plot attractor 2
    nexttile(4)
    j = 2;
    soln = threshlin_ode(W_comp,b_comp,T,X0_cell{i,j});
    plot_ratecurves(soln.X, soln.time, colors_comp);
    axis tight
    ylim = get(gca, 'YLim');
    set(gca, 'YLim', [ylim(1), ylim(2)*1.2]);
    title(sprintf('attractor {%s}', ...
        strjoin(arrayfun(@num2str, idx_range(FPstruct.coreFP{j}), ...
        'UniformOutput', false), ',')))
end

% --- glued network ---
figure('Name', 'full network', 'Color', 'w');
tiledlayout(2, 5, 'TileSpacing', 'compact');
sgtitle('glued network')

% plot graph
nexttile(1)
plot_graph(sA, colors);
title('G(W > -1)')

% plot attrs 1-4
i = numel(sA_cell)+1;
for j = 1:4
    nexttile(j+1);
    X0 = FPstruct_full.corefixpts(j,:)' + 0.1*rand(n,1);
    soln = threshlin_ode(W,b,T,X0_cell{i,j});
    plot_ratecurves(soln.X, soln.time, colors);
    axis tight
    ylim = get(gca, 'YLim');
    set(gca, 'YLim', [ylim(1), ylim(2)*1.2]);
    title(sprintf('attractor {%s}', ...
        strjoin(arrayfun(@num2str, FPstruct_full.coreFP{j}, ...
        'UniformOutput', false), ',')))
end

% plot matrix
axM_full = nexttile(6);
imagesc(axM_full, W);
colormap(axM_full, redblue_brewer());
clim(axM_full, shared_clims);
xticks(axM_full, 1:n); xticklabels(axM_full, 1:n);
yticks(axM_full, 1:n); yticklabels(axM_full, 1:n);
axis(axM_full, 'square'); colorbar(axM_full);
title('W')
% add dividers
hold(axM_full, 'on');
for k = 2:numel(boundaries)-1
    pos = boundaries(k) + 0.5;
    line(axM_full, [0.5, n+0.5], [pos, pos], 'Color', 'm', 'LineWidth', 1);
    line(axM_full, [pos, pos], [0.5, n+0.5], 'Color', 'm', 'LineWidth', 1);
end

% plot attrs 5-8
for j = 5:8
    nexttile(j+2); % j+2 because we skip tile 6
    X0 = FPstruct_full.corefixpts(j,:)' + 0.1*rand(n,1);
    soln = threshlin_ode(W,b,T,X0_cell{i,j});
    plot_ratecurves(soln.X, soln.time, colors);
    axis tight
    ylim = get(gca, 'YLim');
    set(gca, 'YLim', [ylim(1), ylim(2)*1.2]);
    title(sprintf('attractor {%s}', ...
        strjoin(arrayfun(@num2str, FPstruct_full.coreFP{j}, ...
        'UniformOutput', false), ',')))
end

