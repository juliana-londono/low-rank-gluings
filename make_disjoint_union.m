function disjoint_union = make_disjoint_union(graphs)
%copy of make_cyclic_union with 1 changed by 0, so pretty sure this can be
%optimized (Juliana)

%takes a cell array of graphs and returns their cyclic_union
full_size_0 = size(graphs);
cycle_length = full_size_0(2); %the number of graphs in the cycle
running_size = 0;
disjoint_union = zeros(1, 1);
total_size = 0;

%first, figure out how big the matrix is going to be--we need to know this
%to get indexing right
for i = 1:cycle_length
    active_graph = graphs{i};
    full_size = size(active_graph);
    G_i = full_size(1);
    total_size = total_size+ G_i;
end

%now, loop through the graphs and construct the matrix 
for i = 1:cycle_length
    if i == 1
        index = cycle_length;
    else
        index = i-1;
    end %find the index of the graph the i^th graph gets input from
    active_graph = graphs{i};
    full_size = size(active_graph);
    G_i = full_size(1);
    last_graph = graphs{index};
    full_size_2 = size(last_graph);
    G_i_minus_one = full_size_2(1);
    for k = 1:G_i
        for j = 1:G_i
            horiz = j;
            horiz_final = j+running_size;
            vert_final = k+running_size;
            vert = k;
            disjoint_union(vert_final, horiz_final) = active_graph( vert, horiz);
        end
        for j = 1:G_i_minus_one
            horiz_final = mod(running_size - j, total_size)+1;
            vert_final = k+running_size;
            disjoint_union(vert_final, horiz_final) = 0;
        end
    end
    running_size = running_size+G_i;
end


disjoint_union = disjoint_union - diag(diag(disjoint_union));
    
    
    
    
            
    
    