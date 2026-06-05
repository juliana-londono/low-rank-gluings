function sA = make_clique_union(graphs)

%takes a cell array of graphs and returns their clique_union
num_graphs=size(graphs,2);
graph_sizes=zeros(1, num_graphs);
for i=1:num_graphs
    graph_sizes(i)=size(graphs{i},1);
end

n=sum(graph_sizes);

sA=ones(n) - eye(n);
idx=0;

for i=1:num_graphs
    sA(idx+1:idx+graph_sizes(i), idx+1:idx+graph_sizes(i)) = graphs{i};
    idx=idx+graph_sizes(i);
end

    
    
    
    
            
    
    