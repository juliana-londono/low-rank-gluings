% script to compute the fixed points of a couple of examples of low rank
% and rank 1 gluings in general TLNs

close all
clear all

% 'load' for matrices in Fig 3 of paper, 'generate' to generate random TLNs
MODE = 'load';
load_filename = 'low_rank_decompositions_TLNs20260211_160659.mat';

% params
center = -1; % for the W values
spread = 1.5; % for the W values
theta  = 1; % external input
T      = 500; % simulation time for dynamics
print_flag = 0; % do not display native fixed point information
clims = [center - spread/2, center + spread/2]; % global color limits

% load or generate new matrices
% --- LOAD FIG 3 DATA ---
if strcmp(MODE, 'load')
    load(load_filename);
    % --- GENERATE NEW DATA ---
else
    partition = [2, 3, 2]; % choose size of each component
    n = sum(partition); % number of nodes
    N = length(partition); % number of components
    idx = [0, cumsum(partition)];
    full_colors = lines(n);
    gluing_labels = {'low-rank gluing', 'low-rank gluing', ...
        'rank-1 gluing', 'rank-1 gluing'};

    % components
    W_mats = cell(1, N);
    for i = 1:N % for each component
        s = partition(i); % size of module
        Wi = (center - spread/2) + (spread .* rand(s,s)); % rand val
        Wi(logical(eye(s))) = 0; % force diagonal to 0
        W_mats{i} = Wi;
    end

    % generate two low-rank gluings
    for m = 1:2
        W_temp = zeros(n,n);
        for i = 1:N
            for j = 1:N
                row_range = (idx(i)+1):idx(i+1);
                col_range = (idx(j)+1):idx(j+1);
                if i == j % diagonal block is previously generated mat
                    W_temp(row_range, col_range) = W_mats{i};
                else
                    % generate a row vector of random values (one for each column)
                    gamma_vec = (center - spread/2) + (spread .* rand(1, length(col_range)));
                    % multiply a column of ones by that row
                    W_temp(row_range, col_range) = ones(length(row_range), 1) * gamma_vec;
                end
            end
        end
        gluings{m} = W_temp;
    end

    % generate two rank-1 gluings
    for m = 3:4
        W_temp = zeros(n,n);
        for j = 1:N
            col_range = (idx(j)+1):idx(j+1);

            % diagonal block is previously generated mat
            W_temp(col_range, col_range) = W_mats{j};

            % everything else are constant columns
            other_rows = setdiff(1:n, col_range);
            % generate a row vector of random values (one for each column)
            gamma_prime = (center - spread/2) + (spread .* rand(1, length(col_range)));
            % multiply a column of ones by that row
            W_temp(other_rows, col_range) = ones(length(other_rows), 1) * gamma_prime;
        end
        gluings{m} = W_temp;
    end

end

% fps and dynamics

n = sum(partition);
N = length(partition);
graph_labels = arrayfun(@(x) sprintf('component %d', x), 1:N, 'UniformOutput', false);

% --- components ---
for k = 1:N
    W_temp = W_mats{k}; % components
    s = partition(k);
    b = theta * ones(s,1); % external input
    global_inds = (idx(k)+1):idx(k+1);
    colors_comp = full_colors(global_inds, :);

    fprintf('fixed points for module %d:\n', k);
    FPstruct = W2FP(W_temp, b, print_flag);
    num_coreFP = numel(FPstruct.coreFP);

    % fps
    if ~isempty(FPstruct.FP)
        fp_parts = cell(1, length(FPstruct.FP));
        for i = 1:length(FPstruct.FP)
            global_supp = global_inds(FPstruct.FP{i});
            fp_parts{i} = ['{', strjoin(arrayfun(@num2str, global_supp, 'UniformOutput', false), ','), '}'];
        end
        fprintf('FP(W_%d, b_%d) = {%s}\n\n', k, k, strjoin(fp_parts, ','));
    end
end

% --- glued networks ---
for k = 1:length(gluings)
    W_comp = gluings{k};
    b = theta * ones(n, 1);
    fprintf('fixed points for glued network %d (%s):\n', k, gluing_labels{k});
    FPstruct = W2FP(W_comp, b, print_flag);
    num_coreFP = numel(FPstruct.coreFP);

    if ~isempty(FPstruct.FP)
        fp_parts = cell(1, length(FPstruct.FP));
        for i = 1:length(FPstruct.FP)
            fp_parts{i} = ['{', strjoin(arrayfun(@num2str, FPstruct.FP{i}, 'UniformOutput', false), ','), '}'];
        end
        fprintf('FP(W,b) = {%s}\n\n', strjoin(fp_parts, ','));
    end
end

% --- plot all matrices ---
fig_total = figure('Name', 'matrices', 'Units', 'normalized', 'Position', [0.1, 0.1, 0.8, 0.6]);
t_total = tiledlayout(2, 4, 'TileSpacing', 'loose', 'Padding', 'compact');

% --- component matrices ---
for k = 1:N
    ax = nexttile(k);
    W_part = W_mats{k};
    s_part = partition(k);
    global_inds = (idx(k)+1):idx(k+1);

    imagesc(ax, W_part);
    colormap(ax, redblue_brewer());
    clim(ax, clims);
    axis(ax, 'square');
    title(['W_', num2str(k)]);

    xticks(ax, 1:s_part); xticklabels(ax, global_inds);
    yticks(ax, 1:s_part); yticklabels(ax, global_inds);
    colorbar(ax); 
end

% print range of W vals
nexttile(4); axis off;
text(0.5, 0.5, sprintf('centered at -1\nRange: [%.2f, %.2f]', clims(1), clims(2)), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold');

% --- gluings ---
for k = 1:4
    ax = nexttile(k + 4);
    W_plot = gluings{k};

    imagesc(ax, W_plot);
    colormap(ax, redblue_brewer());
    clim(ax, clims);
    axis(ax, 'square');
    title(gluing_labels{k});

    xticks(ax, 1:n); yticks(ax, 1:n);

    % boundary lines
    hold(ax, 'on');
    for p = 2:N
        line_pos = idx(p) + 0.5;
        line(ax, [line_pos line_pos], [0.5 n+0.5], 'Color', [1 0 1], 'LineWidth', 1.5);
        line(ax, [0.5 n+0.5], [line_pos line_pos], 'Color', [1 0 1], 'LineWidth', 1.5);
    end
    hold(ax, 'off');
    colorbar(ax);
end

% --- print menu ---
divider = repmat('=', 1, 50);
fprintf('\n%s\n', divider);
fprintf('          FULL MENU M\n');
fprintf('%s\n', divider);

% find component supports
module_supports = cell(1, N);
for k = 1:N
    W_temp = W_mats{k};
    s = partition(k);
    b = theta * ones(s,1);
    global_inds = (idx(k)+1):idx(k+1);

    FPstruct = W2FP(W_temp, b, print_flag);

    % add option to union with emptyset
    module_supports{k} = {[]};

    % add fixed points (translated to global indices)
    for i = 1:length(FPstruct.FP)
        module_supports{k}{end+1} = global_inds(FPstruct.FP{i});
    end
end

% generate the cartesian product of all module supports and make union
menu_list = module_supports{1}; % start with the entire component 1
% and then add unions with others:
for k = 2:N
    new_menu = {};
    for existing = 1:length(menu_list)
        for next_mod = 1:length(module_supports{k})
            % union the existing combination with the next module's choice
            combined_support = [menu_list{existing}, module_supports{k}{next_mod}];
            new_menu{end+1} = sort(combined_support);
        end
    end
    menu_list = new_menu;
end

% remove empty set
% find the index of the empty union (where all modules chose [])
keep_idx = ~cellfun(@isempty, menu_list);
menu_list = menu_list(keep_idx);

% format for printing
formatted_menu = cell(1, length(menu_list));
for i = 1:length(menu_list)
    formatted_menu{i} = ['{', strjoin(arrayfun(@num2str, menu_list{i}, 'UniformOutput', false), ','), '}'];
end

fprintf('M = { %s }\n', strjoin(formatted_menu, ', '));
fprintf('\ntotal items in Menu: %d\n', length(menu_list));
fprintf('%s\n\n', divider);

% --- check death/survival for rank-1 gluings ---
divider = repmat('=', 1, 50);
fprintf('\n%s\n', divider);
fprintf('   survival of component fixed points for rank-1 gluings\n');
fprintf('%s\n', divider);

for k = 3:4 % rnk-1 gluings
    W_comp = gluings{k};
    b_comp = theta * ones(n, 1);
    gluing_label = gluing_labels{k};

    % fp of glued network
    FPstruct = W2FP(W_comp, b_comp, 0);
    sigmas = FPstruct.FP;

    fprintf('%d fixed points found for %s\n', length(sigmas),gluing_label);

    for i = 1:length(sigmas)
        sigma = sigmas{i};
        fprintf('   {%s} in FP(W,b) \n', strjoin(arrayfun(@num2str, sigma, 'UniformOutput', false), ','));

        for m = 1:N
            % global indices for the m-th module
            mod_indices = (idx(m)+1):idx(m+1);

            % intersect to find the part of the composite FP belonging to this module
            sigma_k = intersect(sigma, mod_indices);

            if isempty(sigma_k)
                % if intersection is empty, component contribution "dies"
                fprintf('    - module %d: [Empty]\n', m);
            else
                % check if this specific intersection is a fixed point of the glued network
                [TF, ~] = check_fixedpt(W_comp, sigma_k, b_comp);

                if TF
                    fprintf('    - module %d: {%s} -> SURVIVES\n', ...
                        m, strjoin(arrayfun(@num2str, sigma_k, 'UniformOutput', false), ','));
                else
                    fprintf('    - module %d: {%s} -> DIES\n', ...
                        m, strjoin(arrayfun(@num2str, sigma_k, 'UniformOutput', false), ','));
                end
            end
        end
        fprintf('  ------------------------------------\n');
    end
end