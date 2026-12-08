%PLOTDATA Script to plot Figs. 5 and 6.

%   Copyright 2022 Tak-Shing Chan

%% Meter Data
% Get data from the library.
data = readtable('data.csv');

% Add virtual meters based on the wiring diagram.
data_vm = data;
data_vm{:,'V01'} = data_vm{:,'L01_M15'}+data_vm{:,'L01_M14'};
data_vm{:,'V02'} = data_vm{:,'L01_M13'}+data_vm{:,'L01_M12'};
data_vm{:,'V03'} = data_vm{:,'L04_M11'}+data_vm{:,'L04_M13'};
data_vm{:,'V04'} = data_vm{:,'L04_M10'}+data_vm{:,'L04_M09'};
data_vm{:,'V28'} = data_vm{:,'V01'}+data_vm{:,'V02'};
data_vm{:,'V34'} = data_vm{:,'V03'}+data_vm{:,'V04'}+ ...
    data_vm{:,'L01_M16'}+data_vm{:,'L01_M09'};

% Write down the true trees.
true_tree = [7 7 7 7 7 7 7 7 7 7 7 7 7;
    1 2 3 4 5 6 8 9 10 11 12 13 14]';
true_tree_vm = [7 7 7 7 7 15 15 16 16 17 17 18 18 19 19 20 20 20 20;
    10 12 13 19 20 3 4 1 2 9 11 8 14 15 16 5 6 17 18]';

%% Daily Analysis
% For each virtual meter setting.
for with_vm = [false true]
    if with_vm
        delta = data_vm;
        tree = digraph(true_tree_vm(:,1),true_tree_vm(:,2));
    else
        delta = data;
        tree = digraph(true_tree(:,1),true_tree(:,2));
    end
    p = size(delta,2);
    results = zeros(105,8);
    probs_dc = zeros(20);
    probs_dcd = zeros(20);

    % For each of the 105 days.
    for d = 1:105
        % Get one day's worth of data.
        X = delta{144*(d-1)+1:144*d,:};

        % Calculate dominance and symmetrized dominance.
        dom = zeros(p);
        for i = 1:p
            for j = 1:p
                dom(i,j) = all(X(:,i)>=X(:,j));
            end
        end
        symdom = dom|dom';

        % Differencing.
        X = diff(X);

        % Method 1. Squared correlation polytree.
        SC = corrcoef(X).^2;
        [~,pred] = minspantree(graph(-SC),'Method','sparse');
        tree_predicted = digraph(pred(pred~=0),find(pred~=0));
        results(d,1) = evaltree(tree,tree_predicted);

        % Method 2. Squared correlation arborescence.
        edges = getDirectedTree(SC);
        tree_predicted = digraph(edges(:,1),edges(:,2));
        results(d,2) = evaltree(tree,tree_predicted);

        % Method 3. Distance correlation polytree.
        DC = dcorrcoef(X);
        [~,pred] = minspantree(graph(-DC),'Method','sparse');
        tree_predicted = digraph(pred(pred~=0),find(pred~=0));
        results(d,3) = evaltree(tree,tree_predicted);

        % Method 4. Distance correlation arborescence.
        edges = getDirectedTree(DC);
        tree_predicted = digraph(edges(:,1),edges(:,2));
        results(d,4) = evaltree(tree,tree_predicted);
        if with_vm
            % Save empirical probabilities of the edges.
            probs_dc = probs_dc+full(adjacency(tree_predicted))/105;
        end

        % Method 5. Squared correlation polytree with symmetric dominance.
        SCSD = SC;
        SCSD(~symdom) = 0;
        [~,pred] = minspantree(graph(-SCSD),'Method','sparse');
        tree_predicted = digraph(pred(pred~=0),find(pred~=0));
        results(d,5) = evaltree(tree,tree_predicted);

        % Method 6. Squared correlation arborescence with dominance.
        SCD = SC;
        SCD(~dom) = 0;
        edges = getDirectedTree(SCD);
        tree_predicted = digraph(edges(:,1),edges(:,2));
        results(d,6) = evaltree(tree,tree_predicted);

        % Method 7. Distance correlation polytree with symmetric dominance.
        DCSD = DC;
        DCSD(~symdom) = 0;
        [~,pred] = minspantree(graph(-DCSD),'Method','sparse');
        tree_predicted = digraph(pred(pred~=0),find(pred~=0));
        results(d,7) = evaltree(tree,tree_predicted);

        % Method 8. Distance correlation arborescence with dominance.
        DCD = DC;
        DCD(~dom) = 0;
        edges = getDirectedTree(DCD);
        tree_predicted = digraph(edges(:,1),edges(:,2));
        results(d,8) = evaltree(tree,tree_predicted);
        if with_vm
            % Save empirical probabilities of the edges.
            probs_dcd = probs_dcd+full(adjacency(tree_predicted))/105;
        end
    end

    % Plot results.
    figure
    boxplot(results)
    if with_vm
        title('With virtual meters')
    else
        title('Without virtual meters')
    end
    xticks(1:8)
    xticklabels({'SCP','SCA','DCP','DCA','SCPD','SCAD','DCPD','DCAD'})
    ylim([-.2 1])
end

%% Composite Analysis
% Calculate dominance.
X = data_vm;
dom = zeros(20);
for i = 1:20
    for j = 1:20
        dom(i,j) = all(X{:,i}>=X{:,j});
    end
end

% Differencing.
X{2:end,:} = diff(X{:,:});
X(1,:) = [];

% Reconstructed tree using distance correlation.
DC = dcorrcoef(X{:,:});
edges = getDirectedTree(DC);
weights = probs_dc(sub2ind(size(probs_dc),edges(:,1),edges(:,2)));
G = digraph(edges(:,1),edges(:,2),weights);
false_edges = setdiff(edges,true_tree_vm,'rows');

% Plot the tree (red indicates incorrect edges).
figure
h = plot(G,'LineWidth',5*G.Edges.Weight);
highlight(h,false_edges(:,1),false_edges(:,2),'EdgeColor','r')
title('Without dominance')

% Reconstructed tree using distance correlation with dominance.
DCD = DC;
DCD(~dom) = 0;
edges = getDirectedTree(DCD);
weights = probs_dcd(sub2ind(size(probs_dcd),edges(:,1),edges(:,2)));
G = digraph(edges(:,1),edges(:,2),weights);
false_edges = setdiff(edges,true_tree_vm,'rows');

% Plot the tree (red indicates incorrect edges).
figure
h = plot(G,'LineWidth',5*G.Edges.Weight);
highlight(h,false_edges(:,1),false_edges(:,2),'EdgeColor','r')
title('With dominance')
