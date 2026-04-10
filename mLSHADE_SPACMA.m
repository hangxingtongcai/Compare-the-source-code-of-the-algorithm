% function [bsf_fit_var,bsf_solution,Conv] = mLSHADE_SPACMA(max_nfes,lb,ub,problem_size,fhd,func)
% 
% % clc;
% % clear all;
% % 
% % format long;
% % format compact;
% Conv = zeros(1,max_nfes);
% L_Rate= 0.80;
% k1=3;
% val_2_reach = 10^(-8);
% % fhd=@cec17_func;
% % num_prbs = 30;
% % runs =51;
% % RecordFEsFactor = ...
% %     [0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.4, ...
% %     0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
% % progress = numel(RecordFEsFactor);
% 
% % for problem_size = [10 30 50 100]
% 
%     % max_nfes = 10000 * problem_size;
%     rand('seed', sum(100 * clock));
%     % lu = [-100 * ones(1, problem_size); 100 * ones(1, problem_size)];
%     lu = [lb * ones(1, problem_size); ub * ones(1, problem_size)];
%     % fprintf('Running LSHADE-SPACMA algorithm\n')
% 
%     % for func = 1:30
%         optimum = func * 100.0;
% 
%         %% Record the best results
%         outcome = [];
% 
%         % fprintf('\n-------------------------------------------------------\n')
%         % fprintf('Function = %d, Dimension size = %d\n', func, problem_size)
% 
%         % allerrorvals = zeros(progress, runs);
% 
%         % for run_id = 1 : runs
%             nfes = 0;
%             run_funcvals = [];
% 
%             %%  parameter settings for L-SHADE
%             p_best_rate = 0.11;    
%             arc_rate = 1.4; 
%             memory_size = 5; 
%             pop_size = 18*problem_size;
%             max_pop_size = pop_size;
%             min_pop_size = 4.0;
% 
%             %%  parameter settings for Hybridization
%             First_calss_percentage=0.5;
% 
%             %% Initialize the main population
%             popold = repmat(lu(1, :), pop_size, 1) + rand(pop_size, problem_size) .* (repmat(lu(2, :) - lu(1, :), pop_size, 1));
%             pop = popold; % the old population becomes the current population
% 
%             fitness = feval(fhd,pop',func);
%             fitness = fitness';
% 
%             bsf_fit_var = 1e+30;
%             bsf_index = 0;
%             bsf_solution = zeros(1, problem_size);
% 
%             %%%%%%%%%%%%%%%%%%%%%%%% for out
%             for i = 1 : pop_size
%                 nfes = nfes + 1;
%                 if (fitness(i) < bsf_fit_var && isreal(pop(i, :)) && sum(isnan(pop(i, :)))==0 && min(pop(i, :))>=-100 && max(pop(i, :))<=100)
%                     bsf_fit_var = fitness(i);
%                     bsf_solution = pop(i, :);
%                     bsf_index = i;
%                 end
% 
%                 if nfes > max_nfes;
%                     break; 
%                 end
%             end
%             %%%%%%%%%%%%%%%%%%%%%%%% for out
% 
%             run_funcvals = [run_funcvals;ones(pop_size,1)*bsf_fit_var];
% 
% 
%             memory_sf = 0.5 .* ones(memory_size, 1);
%             memory_cr = 0.5 .* ones(memory_size, 1);
%             memory_pos = 1;
% 
%             archive.NP = arc_rate * pop_size; % the maximum size of the archive
%             archive.pop = zeros(0, problem_size); % the solutions stored in te archive
%             archive.funvalues = zeros(0, 1); % the function value of the archived solutions
% 
%             memory_1st_class_percentage = First_calss_percentage.* ones(memory_size, 1); % Class#1 probability for Hybridization 
% 
%             %% Initialize CMAES parameters
%             sigma = 0.5;          % coordinate wise standard deviation (step size)
%             xmean = rand(problem_size,1);    % objective variables initial point
%             mu = pop_size/2;               % number of parents/points for recombination
%             weights = log(mu+1/2)-log(1:mu)'; % muXone array for weighted recombination
%             mu = floor(mu);
%             weights = weights/sum(weights);     % normalize recombination weights array
%             mueff=sum(weights)^2/sum(weights.^2); % variance-effectiveness of sum w_i x_i
% 
%             % Strategy parameter setting: Adaptation
%             cc = (4 + mueff/problem_size) / (problem_size+4 + 2*mueff/problem_size); % time constant for cumulation for C
%             cs = (mueff+2) / (problem_size+mueff+5);  % t-const for cumulation for sigma control
%             c1 = 2 / ((problem_size+1.3)^2+mueff);    % learning rate for rank-one update of C
%             cmu = min(1-c1, 2 * (mueff-2+1/mueff) / ((problem_size+2)^2+mueff));  % and for rank-mu update
%             damps = 1 + 2*max(0, sqrt((mueff-1)/(problem_size+1))-1) + cs; % damping for sigma usually close to 1
% 
%             % Initialize dynamic (internal) strategy parameters and constants
%             pc = zeros(problem_size,1);
%             ps = zeros(problem_size,1);   % evolution paths for C and sigma
%             B = eye(problem_size,problem_size);                       % B defines the coordinate system
%             D = ones(problem_size,1);                      % diagonal D defines the scaling
%             C = B * diag(D.^2) * B';            % covariance matrix C
%             invsqrtC = B * diag(D.^-1) * B';    % C^-1/2
%             eigeneval = 0;                      % track update of B and D
%             chiN=problem_size^0.5*(1-1/(4*problem_size)+1/(21*problem_size^2));  % expectation of
% 
% 
%             %% main loop
%             Hybridization_flag=1; % Indicator flag if we need to Activate CMAES Hybridization
%             Conv(1,1:nfes) = min(bsf_fit_var);
%             while nfes < max_nfes
% 
%                 pop = popold; % the old population becomes the current population
%                 [temp_fit, sorted_index] = sort(fitness, 'ascend');
% 
%                 if nfes < max_nfes/2
%                     num = floor(0.99*pop_size);              
%                     sorted_index1 = sorted_index(num:end);
%                     pop(sorted_index1,:) = repmat(pop(sorted_index(1)), pop_size-num+1, 1) + rand(pop_size-num+1, problem_size) .* (repmat(pop(sorted_index(1)) - pop(sorted_index(2)), pop_size-num+1, 1));
%                 end
%                 pop = boundConstraint(pop, popold, lb, ub);
% 
%                 mem_rand_index = ceil(memory_size * rand(pop_size, 1));
%                 mu_sf = memory_sf(mem_rand_index);
%                 mu_cr = memory_cr(mem_rand_index);
%                 mem_rand_ratio = rand(pop_size, 1);
% 
%                 %% for generating crossover rate
%                 cr = normrnd(mu_cr, 0.1);
%                 term_pos = find(mu_cr == -1);
%                 cr(term_pos) = 0;
%                 cr = min(cr, 1);
%                 cr = max(cr, 0);
% 
%                 %% for generating scaling factor
%                 if(nfes <= 0.5*max_nfes)
%                     sf=0.5+.1*rand(pop_size, 1);
%                     pos = find(sf <= 0);
% 
%                     while ~ isempty(pos)
%                         sf(pos)=0.5+0.1*rand(length(pos), 1);
%                         pos = find(sf <= 0);
%                     end
%                 else
%                     sf = mu_sf + 0.1 * tan(pi * (rand(pop_size, 1) - 0.5));
% 
%                     pos = find(sf <= 0);
% 
%                     while ~ isempty(pos)
%                         sf(pos) = mu_sf(pos) + 0.1 * tan(pi * (rand(length(pos), 1) - 0.5));
%                         pos = find(sf <= 0);
%                     end
%                 end
%                 sf = min(sf, 1);
% 
%                 %% for generating Hybridization Class probability
%                 Class_Select_Index=(memory_1st_class_percentage(mem_rand_index)>=mem_rand_ratio);
%                 if(Hybridization_flag==0)
%                     Class_Select_Index=or(Class_Select_Index,~Class_Select_Index);%All will be in class#1
%                 end
% 
%                 %%
%                 r0 = [1 : pop_size];
%                 popAll = [pop; archive.pop];
%                 [r1, r2] = gnR1R2(pop_size, size(popAll, 1), r0);
% 
%                 pNP = max(round(p_best_rate * pop_size), 2); %% choose at least two best solutions
%                 randindex = ceil(rand(1, pop_size) .* pNP); %% select from [1, 2, 3, ..., pNP]
%                 randindex = max(1, randindex); %% to avoid the problem that rand = 0 and thus ceil(rand) = 0
%                 pbest = pop(sorted_index(randindex), :); %% randomly choose one of the top 100p% solutions
% 
%                 Ri1=1:pop_size;
%                 Rank1=k1*(pop_size-Ri1)+1;
%                 Pr1=Rank1./sum(Rank1);
%                 pop1 = [];
%                 r11 =randsample(pop_size,pop_size,true,Pr1); 
%                 for j = 1:pop_size 
%                     jj = r11(j) ;
%                     pop1(j,:) = pop(sorted_index(jj), :);
%                 end
% 
%                 vi=[];
%                 temp=[];
%                 if(sum(Class_Select_Index)~=0)
%                     % vi(Class_Select_Index,:) = pop(Class_Select_Index,:) + sf(Class_Select_Index, ones(1, problem_size)) .* (pbest(Class_Select_Index,:) - pop(Class_Select_Index,:) + pop(r1(Class_Select_Index), :) - popAll(r2(Class_Select_Index), :));
%                     vi(Class_Select_Index,:) = pop(Class_Select_Index,:) + sf(Class_Select_Index, ones(1, problem_size)) .* (pbest(Class_Select_Index,:) - pop(Class_Select_Index,:) + pop1((Class_Select_Index), :) - popAll(r2(Class_Select_Index), :));
%                 end
% 
%                 if(sum(~Class_Select_Index)~=0)
%                     for k=1:sum(~Class_Select_Index)
%                         temp(:,k) = xmean + sigma * B * (D .* randn(problem_size,1)); % m + sig * Normal(0,C)
%                     end
%                     vi(~Class_Select_Index,:) = temp';
%                 end
% 
%                 if(~isreal(vi))
%                     Hybridization_flag=0;
%                     continue;
%                 end
% 
% 
%                 % vi = boundConstraint(vi, pop, lu);
%                 vi = boundConstraint(vi, pop, lb, ub);
% 
% 
%                 mask = rand(pop_size, problem_size) > cr(:, ones(1, problem_size)); % mask is used to indicate which elements of ui comes from the parent
%                 rows = (1 : pop_size)'; cols = floor(rand(pop_size, 1) * problem_size)+1; % choose one position where the element of ui doesn't come from the parent
%                 jrand = sub2ind([pop_size problem_size], rows, cols); mask(jrand) = false;
%                 ui = vi; ui(mask) = pop(mask);
% 
%                 children_fitness = feval(fhd, ui', func);
%                 children_fitness = children_fitness';
% 
%                 nfes1=nfes;
%                 %%%%%%%%%%%%%%%%%%%%%%%% for out
%                 for i = 1 : pop_size
%                     nfes = nfes + 1;
%                     if (children_fitness(i) < bsf_fit_var && isreal(ui(i, :)) && sum(isnan(ui(i, :)))==0 && min(ui(i, :))>=-100 && max(ui(i, :))<=100)
%                         bsf_fit_var = children_fitness(i);
%                         bsf_solution = ui(i, :);
%                         bsf_index = i;
%                     end
% 
%                     if nfes > max_nfes;
%                         break;
%                     end
%                 end
%                 Conv(1,nfes1:nfes) = bsf_fit_var;
%                 %%%%%%%%%%%%%%%%%%%%%%%% for out
% 
%                 run_funcvals = [run_funcvals;ones(pop_size,1)*bsf_fit_var];
% 
%                 dif = abs(fitness - children_fitness);
% 
% 
%                 %% I == 1: the parent is better; I == 2: the offspring is better
%                 Child_is_better_index = (fitness > children_fitness);
%                 goodCR = cr(Child_is_better_index == 1);
%                 goodF = sf(Child_is_better_index == 1);
%                 dif_val = dif(Child_is_better_index == 1);
%                 dif_val_Class_1 = dif(and(Child_is_better_index,Class_Select_Index) == 1);
%                 dif_val_Class_2 = dif(and(Child_is_better_index,~Class_Select_Index) == 1);
% 
%                 archive = updateArchive(archive, popold(Child_is_better_index == 1, :), fitness(Child_is_better_index == 1));
% 
%                 [fitness, Child_is_better_index] = min([fitness, children_fitness], [], 2);
% 
%                 popold = pop;
%                 popold(Child_is_better_index == 2, :) = ui(Child_is_better_index == 2, :);
% 
%                 num_success_params = numel(goodCR);
% 
%                 if num_success_params > 0
%                     sum_dif = sum(dif_val);
%                     dif_val = dif_val / sum_dif;
% 
%                     %% for updating the memory of scaling factor
%                     memory_sf(memory_pos) = (dif_val' * (goodF .^ 2)) / (dif_val' * goodF);
% 
%                     %% for updating the memory of crossover rate
%                     if max(goodCR) == 0 || memory_cr(memory_pos)  == -1
%                         memory_cr(memory_pos)  = -1;
%                     else
%                         memory_cr(memory_pos) = (dif_val' * (goodCR .^ 2)) / (dif_val' * goodCR);
%                     end
% 
%                     if (Hybridization_flag==1)% if the Hybridization is activated
%                         memory_1st_class_percentage(memory_pos) = memory_1st_class_percentage(memory_pos)*L_Rate+ (1-L_Rate)*(sum(dif_val_Class_1) / (sum(dif_val_Class_1) + sum(dif_val_Class_2)));
%                         memory_1st_class_percentage(memory_pos)=min(memory_1st_class_percentage(memory_pos),0.8);
%                         memory_1st_class_percentage(memory_pos)=max(memory_1st_class_percentage(memory_pos),0.2);
%                     end
% 
%                     memory_pos = memory_pos + 1;
%                     if memory_pos > memory_size;  memory_pos = 1; end
%                 end
% 
%                 %% for resizing the population size
%                 plan_pop_size = round((((min_pop_size - max_pop_size) / max_nfes) * nfes) + max_pop_size);
% 
%                 if pop_size > plan_pop_size
%                     reduction_ind_num = pop_size - plan_pop_size;
%                     if pop_size - reduction_ind_num <  min_pop_size; reduction_ind_num = pop_size - min_pop_size;end
% 
%                     pop_size = pop_size - reduction_ind_num;
%                     for r = 1 : reduction_ind_num
%                         [valBest, indBest] = sort(fitness, 'ascend');
%                         worst_ind = indBest(end);
%                         popold(worst_ind,:) = [];
%                         pop(worst_ind,:) = [];
%                         fitness(worst_ind,:) = [];
%                         Child_is_better_index(worst_ind,:) = [];
%                     end
% 
%                     archive.NP = round(arc_rate * pop_size);
% 
%                     if size(archive.pop, 1) > archive.NP
%                         % rndpos = randperm(size(archive.pop, 1));
%                         % rndpos = rndpos(1 : archive.NP);
%                         % archive.pop = archive.pop(rndpos, :);
% 
%                          [~, sortIdx] = sort(archive.funvalues);
%                          bestIdx = sortIdx(1:archive.NP);
%                          archive.pop = popAll(bestIdx, :);
%                          archive.funvalues = archive.funvalues(bestIdx, :);  
% 
%                     end
% 
%                     %% update CMA parameters
%                     mu = pop_size/2;               % number of parents/points for recombination 
%                     weights = log(mu+1/2)-log(1:mu)'; % muXone array for weighted recombination
%                     mu = floor(mu);
%                     weights = weights/sum(weights);     % normalize recombination weights array
%                     mueff=sum(weights)^2/sum(weights.^2); % variance-effectiveness of sum w_i x_i
%                 end
% 
%                 %% CMAES Adaptation
%                 if(Hybridization_flag==1)
%                     % Sort by fitness and compute weighted mean into xmean
%                     [~, popindex] = sort(fitness);  % minimization
%                     xold = xmean;
%                     xmean = popold(popindex(1:mu),:)' * weights;  % recombination, new mean value
% 
%                     % Cumulation: Update evolution paths
%                     ps = (1-cs) * ps ...
%                         + sqrt(cs*(2-cs)*mueff) * invsqrtC * (xmean-xold) / sigma;
%                     hsig = sum(ps.^2)/(1-(1-cs)^(2*nfes/pop_size))/problem_size < 2 + 4/(problem_size+1);
%                     pc = (1-cc) * pc ...
%                         + hsig * sqrt(cc*(2-cc)*mueff) * (xmean-xold) / sigma;
% 
%                     % Adapt covariance matrix C
%                     artmp = (1/sigma) * (popold(popindex(1:mu),:)' - repmat(xold,1,mu));  % mu difference vectors
%                     C = (1-c1-cmu) * C ...                   % regard old matrix
%                         + c1 * (pc * pc' ...                % plus rank one update
%                         + (1-hsig) * cc*(2-cc) * C) ... % minor correction if hsig==0
%                         + cmu * artmp * diag(weights) * artmp'; % plus rank mu update
% 
%                     % Adapt step size sigma
%                     sigma = sigma * exp((cs/damps)*(norm(ps)/chiN - 1));
% 
%                     % Update B and D from C
%                     if nfes - eigeneval > pop_size/(c1+cmu)/problem_size/10  % to achieve O(problem_size^2)
%                         eigeneval = nfes;
%                         C = triu(C) + triu(C,1)'; % enforce symmetry
%                         if(sum(sum(isnan(C)))>0 || sum(sum(~isfinite(C)))>0 || ~isreal(C))
%                             Hybridization_flag=0;
%                             continue;
%                         end
%                         [B,D] = eig(C);           % eigen decomposition, B==normalized eigenvectors
%                         D = sqrt(diag(D));        % D contains standard deviations now
%                         invsqrtC = B * diag(D.^-1) * B';
%                     end
% 
%                 end
% 
%             end %%%%%%%%nfes
% 
%             %% Violation Checking
%             if(max(bsf_solution)>100)
%                 fprintf('%d th run, Above Max\n', run_id)
%             end
% 
%             if(min(bsf_solution)<-100)
%                 fprintf('%d th run, Below Min\n', run_id)
%             end
% 
%             if(~isreal(bsf_solution))
%                 fprintf('%d th run, Complix\n', run_id)
%             end
% 
%             bsf_error_val = abs(bsf_fit_var - optimum);
%             if bsf_error_val < val_2_reach
%                 bsf_error_val = 0;
%             end
% 
%             if(sum(isnan(bsf_solution))>0)
%                 fprintf('%d th run, NaN\n', run_id)
%             end
% 
%             % fprintf('%d th run, best-so-far error value = %1.8e\n', run_id , bsf_error_val)
%             outcome = [outcome bsf_error_val];
%             Conv = Conv(1,1:max_nfes); 
%             Conv(1,max_nfes) = bsf_fit_var;
%             %% From Noor Code ( print files )
%             % errorVals= [];
%             % for w = 1 : progress
%             %     bestold = run_funcvals(RecordFEsFactor(w) * max_nfes) - optimum;
%             %     if abs(bestold)>1e-8
%             %         errorVals(w)= abs(bestold);
%             %     else
%             %         bestold=0;
%             %         errorVals(w)= bestold;
%             %     end
%             % end
%             % allerrorvals(:, run_id) = errorVals;
% 
%         % end %% end 1 run
% 
%         % fprintf('\n')
%         % fprintf('min error value = %1.8e, max = %1.8e, median = %1.8e, mean = %1.8e, std = %1.8e\n', min(outcome), max(outcome), median(outcome), mean(outcome), std(outcome))
%         % 
%         % 
%         % file_name=sprintf('Results\\LSHADE_SPACMA_CEC2017_Problem#%s_problemSize#%s',int2str(func),int2str(problem_size));
%         % save(file_name,'outcome', 'allerrorvals');
%         % 
%         % 
%         % file_name=sprintf('Results\\LSHADE_SPACMA_%s_%s.txt',int2str(func),int2str(problem_size));
%         % save(file_name, 'allerrorvals', '-ascii');
% 
%     % end %% end 1 function run
% 
% % end
% end
%%
function [bsf_fit_var, bsf_solution, Conv] = mLSHADE_SPACMA(pop_size, max_iter, lower_bound, upper_bound, variables_no, fobj)
    % 改进的LSHADE-SPACMA算法实现
    % 接口：[bsf_fit_var, bsf_solution, Conv] = mLSHADE_SPACMA(pop_size, max_iter, lower_bound, upper_bound, variables_no, fobj)
    % 参数说明：
    %   pop_size - 初始种群大小
    %   max_iter - 最大迭代次数
    %   lower_bound - 变量下界（标量或1×variables_no向量）
    %   upper_bound - 变量上界（标量或1×variables_no向量）
    %   variables_no - 问题维度（必须为2,10,30,50,100之一）
    %   fobj - 目标函数句柄
    
    % 初始化收敛曲线
    max_nfes = max_iter * pop_size;  % 最大函数评价次数
    Conv = zeros(1, max_nfes);
    L_Rate = 0.80;
    k1 = 3;
    val_2_reach = 10^(-8);
    
    % 随机数种子初始化
    rand('seed', sum(100 * clock));
    
    % 处理边界条件，确保维度匹配
    if length(lower_bound) == 1
        lb_vec = lower_bound * ones(1, variables_no);
    elseif length(lower_bound) == variables_no
        lb_vec = lower_bound;
    else
        error('lower_bound的维度必须是1或与variables_no相同');
    end
    
    if length(upper_bound) == 1
        ub_vec = upper_bound * ones(1, variables_no);
    elseif length(upper_bound) == variables_no
        ub_vec = upper_bound;
    else
        error('upper_bound的维度必须是1或与variables_no相同');
    end
    lu = [lb_vec; ub_vec];
    
    % 从目标函数句柄中提取函数编号
    func = get_function_number(fobj);
    optimum = func * 100.0;
    
    % 初始化变量
    nfes = 0;
    run_funcvals = [];
   
    %% L-SHADE参数设置
    p_best_rate = 0.11;    
    arc_rate = 1.4; 
    memory_size = 5; 
    max_pop_size = pop_size;
    min_pop_size = 4.0;
    
    %% 混合策略参数设置
    First_calss_percentage = 0.5;
    
    %% 初始化主种群
    popold = repmat(lu(1, :), pop_size, 1) + rand(pop_size, variables_no) .* (repmat(lu(2, :) - lu(1, :), pop_size, 1));
    pop = popold;  % 旧种群成为当前种群
    
    % 计算初始适应度
    fitness = fobj(pop);
    fitness = fitness';

    % 初始化最优解
    bsf_fit_var = 1e+30;
    bsf_solution = zeros(1, variables_no);
    
    for i = 1 : pop_size
        nfes = nfes + 1;
        if (fitness(i) < bsf_fit_var && isreal(pop(i, :)) && sum(isnan(pop(i, :))) == 0 && ...
                all(pop(i, :) >= lower_bound) && all(pop(i, :) <= upper_bound))
            bsf_fit_var = fitness(i);
            bsf_solution = pop(i, :);
        end
        
        if nfes > max_nfes
            break; 
        end
    end
    
    run_funcvals = [run_funcvals; ones(pop_size, 1) * bsf_fit_var];

    % 初始化参数记忆库
    memory_sf = 0.5 .* ones(memory_size, 1);
    memory_cr = 0.5 .* ones(memory_size, 1);
    memory_pos = 1;
    
    % 初始化存档
    archive.NP = arc_rate * pop_size;  % 存档的最大大小
    archive.pop = zeros(0, variables_no);  % 存档中的解
    archive.funvalues = zeros(0, 1);  % 存档解的函数值
    
    % 混合策略类别概率记忆
    memory_1st_class_percentage = First_calss_percentage .* ones(memory_size, 1);
    
    %% 初始化CMAES参数
    sigma = 0.5;  % 坐标方向标准差（步长）
    xmean = rand(variables_no, 1);  % 目标变量初始点
    mu = pop_size / 2;  % 用于重组的父代数量
    weights = log(mu + 1/2) - log(1:mu)';  % 重组权重
    mu = floor(mu);
    weights = weights / sum(weights);  % 归一化权重
    mueff = sum(weights)^2 / sum(weights.^2);  % 权重有效性
    
    % CMAES自适应参数
    cc = (4 + mueff / variables_no) / (variables_no + 4 + 2 * mueff / variables_no);
    cs = (mueff + 2) / (variables_no + mueff + 5);
    c1 = 2 / ((variables_no + 1.3)^2 + mueff);
    cmu = min(1 - c1, 2 * (mueff - 2 + 1/mueff) / ((variables_no + 2)^2 + mueff));
    damps = 1 + 2 * max(0, sqrt((mueff - 1)/(variables_no + 1)) - 1) + cs;

    % 初始化进化路径和协方差矩阵
    pc = zeros(variables_no, 1);
    ps = zeros(variables_no, 1);
    B = eye(variables_no);
    D = ones(variables_no, 1);
    C = B * diag(D.^2) * B';
    invsqrtC = B * diag(D.^-1) * B';
    eigeneval = 0;
    chiN = variables_no^0.5 * (1 - 1/(4*variables_no) + 1/(21*variables_no^2));
    
    %% 主循环
    Hybridization_flag = 1;  % CMAES混合策略激活标志
    Conv(1, 1:nfes) = min(bsf_fit_var);
    
    while nfes < max_nfes
        pop = popold;  % 旧种群成为当前种群
        [~, sorted_index] = sort(fitness, 'ascend');
        
        % 早期种群多样性保持
        if nfes < max_nfes / 2
            % 计算需要替换的个体比例（5%）
            ratio = 0.05;
            num_to_replace = max(2, floor(ratio * pop_size));  % 至少替换2个个体
            start_idx = pop_size - num_to_replace + 1;
            
            % 确保索引范围有效
            if start_idx < 1
                start_idx = 1;
            end
            
            sorted_index1 = sorted_index(start_idx:end);
            num_elements = length(sorted_index1);  % 实际需要替换的个体数量
            
            % 生成新解，确保维度匹配
            pop(sorted_index1, :) = repmat(pop(sorted_index(1)), num_elements, 1) + ...
                rand(num_elements, variables_no) .* ...
                (repmat(pop(sorted_index(1)) - pop(sorted_index(2)), num_elements, 1));
        end
        
        % 边界处理
        pop = boundConstraint(pop, popold, lower_bound, upper_bound);

        % 从记忆库中选择参数
        mem_rand_index = ceil(memory_size * rand(pop_size, 1));
        mu_sf = memory_sf(mem_rand_index);
        mu_cr = memory_cr(mem_rand_index);
        mem_rand_ratio = rand(pop_size, 1);
        
        %% 生成交叉率CR
        cr = normrnd(mu_cr, 0.1, pop_size, 1);  % 显式指定长度为当前pop_size
        term_pos = find(mu_cr == -1);
        if ~isempty(term_pos)
            term_pos = term_pos(term_pos <= length(cr));  % 确保索引有效
            cr(term_pos) = 0;
        end
        cr = min(cr, 1);
        cr = max(cr, 0);

        %% 生成缩放因子F
        if nfes <= 0.5 * max_nfes
            sf = 0.5 + 0.1 * rand(pop_size, 1);  % 显式指定长度
            pos = find(sf <= 0);
            while ~isempty(pos)
                sf(pos) = 0.5 + 0.1 * rand(length(pos), 1);
                pos = find(sf <= 0);
            end
        else
            sf = mu_sf + 0.1 * tan(pi * (rand(pop_size, 1) - 0.5));  % 显式指定长度
            pos = find(sf <= 0);
            while ~isempty(pos)
                sf(pos) = mu_sf(pos) + 0.1 * tan(pi * (rand(length(pos), 1) - 0.5));
                pos = find(sf <= 0);
            end
        end
        sf = min(sf, 1);
        
        %% 混合策略类别选择
        Class_Select_Index = (memory_1st_class_percentage(mem_rand_index) >= mem_rand_ratio);
        % 确保Class_Select_Index长度与当前种群大小一致
        Class_Select_Index = Class_Select_Index(1:pop_size);
        if length(Class_Select_Index) < pop_size
            Class_Select_Index = [Class_Select_Index; false(pop_size - length(Class_Select_Index), 1)];
        end
        
        if Hybridization_flag == 0
            Class_Select_Index = true(pop_size, 1);  % 全部属于第一类
        end
        
        %% 生成差分向量索引
        r0 = 1 : pop_size;
        popAll = [pop; archive.pop];
        [r1, r2] = gnR1R2(pop_size, size(popAll, 1), r0);
        
        % 选择pbest个体
        pNP = max(round(p_best_rate * pop_size), 2);
        randindex = ceil(rand(1, pop_size) .* pNP);
        randindex = max(1, randindex);
        pbest = pop(sorted_index(randindex), :);
        
        % 基于排名的选择
        Ri1 = 1 : pop_size;
        Rank1 = k1 * (pop_size - Ri1) + 1;
        Pr1 = Rank1 ./ sum(Rank1);
        pop1 = [];
        r11 = randsample(pop_size, pop_size, true, Pr1); 
        for j = 1 : pop_size 
            jj = r11(j);
            pop1(j, :) = pop(sorted_index(jj), :);
        end

        %% 生成子代
        vi = [];
        temp = [];
        if sum(Class_Select_Index) ~= 0
            % 第一类策略：LSHADE变异
            vi(Class_Select_Index, :) = pop(Class_Select_Index, :) + ...
                sf(Class_Select_Index, ones(1, variables_no)) .* ...
                (pbest(Class_Select_Index, :) - pop(Class_Select_Index, :) + ...
                pop1(Class_Select_Index, :) - popAll(r2(Class_Select_Index), :));
        end
        
        if sum(~Class_Select_Index) ~= 0
            % 第二类策略：CMAES变异
            for k = 1 : sum(~Class_Select_Index)
                temp(:, k) = xmean + sigma * B * (D .* randn(variables_no, 1));
            end
            vi(~Class_Select_Index, :) = temp';
        end
        
        % 检查解的有效性
        if ~isreal(vi)
            Hybridization_flag = 0;
            continue;
        end

        % 子代边界处理
        vi = boundConstraint(vi, pop, lower_bound, upper_bound);

        %% 交叉操作
        mask = rand(pop_size, variables_no) > cr(:, ones(1, variables_no));
        rows = (1 : pop_size)'; 
        cols = floor(rand(pop_size, 1) * variables_no) + 1;
        jrand = sub2ind([pop_size variables_no], rows, cols); 
        mask(jrand) = false;
        ui = vi; 
        ui(mask) = pop(mask);

        %% 评价子代
        children_fitness = fobj(ui);
        children_fitness = children_fitness';
        
        nfes1 = nfes;
        % 更新最优解
        for i = 1 : pop_size
            nfes = nfes + 1;
            if (children_fitness(i) < bsf_fit_var && isreal(ui(i, :)) && ...
                    sum(isnan(ui(i, :))) == 0 && all(ui(i, :) >= lower_bound) && ...
                    all(ui(i, :) <= upper_bound))
                bsf_fit_var = children_fitness(i);
                bsf_solution = ui(i, :);
            end
            
            if nfes > max_nfes
                break;
            end
        end
        
        % 更新收敛曲线
        if nfes <= max_nfes
            Conv(1, nfes1:nfes) = bsf_fit_var;
        else
            Conv(1, nfes1:max_nfes) = bsf_fit_var;
        end
        
        run_funcvals = [run_funcvals; ones(pop_size, 1) * bsf_fit_var];
        
        %% 选择与存档更新
        dif = abs(fitness - children_fitness);
        current_size = length(fitness);
        Child_is_better_index = (fitness > children_fitness);
        
        % 确保索引长度匹配
        if length(Child_is_better_index) > current_size
            Child_is_better_index = Child_is_better_index(1:current_size);
        elseif length(Child_is_better_index) < current_size
            Child_is_better_index = [Child_is_better_index; false(current_size - length(Child_is_better_index), 1)];
        end
        
        % 现在安全地使用逻辑索引
        goodCR = cr;  % cr已与current_size同步
        goodCR = goodCR(Child_is_better_index == 1);
        
        goodF = sf;  % sf已与current_size同步
        goodF = goodF(Child_is_better_index == 1);
        
        dif_val = dif(Child_is_better_index == 1);
        dif_val_Class_1 = dif(and(Child_is_better_index, Class_Select_Index) == 1);
        dif_val_Class_2 = dif(and(Child_is_better_index, ~Class_Select_Index) == 1);
        
        % 更新存档（确保只使用有效索引）
        valid_indices = Child_is_better_index == 1;
        if sum(valid_indices) > 0
            archive = updateArchive(archive, popold(valid_indices, :), fitness(valid_indices));
        end
        
        % 保留较优个体
        [fitness, Child_is_better_index] = min([fitness, children_fitness], [], 2);
        
        % 确保赋值时索引有效
        valid_update_indices = Child_is_better_index == 2;
        valid_update_indices = valid_update_indices(1:min(length(valid_update_indices), size(ui, 1)));
        popold(valid_update_indices, :) = ui(valid_update_indices, :);
        
        %% 参数自适应更新
        num_success_params = numel(goodCR);
        if num_success_params > 0
            sum_dif = sum(dif_val);
            dif_val = dif_val / sum_dif;
            
            % 更新缩放因子记忆
            memory_sf(memory_pos) = (dif_val' * (goodF .^ 2)) / (dif_val' * goodF);
            
            % 更新交叉率记忆
            if max(goodCR) == 0 || memory_cr(memory_pos) == -1
                memory_cr(memory_pos) = -1;
            else
                memory_cr(memory_pos) = (dif_val' * (goodCR .^ 2)) / (dif_val' * goodCR);
            end
            
            % 更新混合策略概率
            if Hybridization_flag == 1
                if (sum(dif_val_Class_1) + sum(dif_val_Class_2)) > 0
                    memory_1st_class_percentage(memory_pos) = ...
                        memory_1st_class_percentage(memory_pos) * L_Rate + ...
                        (1 - L_Rate) * (sum(dif_val_Class_1) / (sum(dif_val_Class_1) + sum(dif_val_Class_2)));
                    memory_1st_class_percentage(memory_pos) = min(memory_1st_class_percentage(memory_pos), 0.8);
                    memory_1st_class_percentage(memory_pos) = max(memory_1st_class_percentage(memory_pos), 0.2);
                end
            end
            
            memory_pos = memory_pos + 1;
            if memory_pos > memory_size
                memory_pos = 1;
            end
        end
        
        %% 种群大小调整
        plan_pop_size = round((((min_pop_size - max_pop_size) / max_nfes) * nfes) + max_pop_size);
        if pop_size > plan_pop_size
            reduction_ind_num = pop_size - plan_pop_size;
            if pop_size - reduction_ind_num < min_pop_size
                reduction_ind_num = pop_size - min_pop_size;
            end
            
            pop_size = pop_size - reduction_ind_num;
            for r = 1 : reduction_ind_num
                [~, indBest] = sort(fitness, 'ascend');
                worst_ind = indBest(end);
                popold(worst_ind, :) = [];
                pop(worst_ind, :) = [];
                fitness(worst_ind, :) = [];
                Child_is_better_index(worst_ind, :) = [];
            end
            
            % 调整存档大小
            archive.NP = round(arc_rate * pop_size);
            if size(archive.pop, 1) > archive.NP
                [~, sortIdx] = sort(archive.funvalues);
                bestIdx = sortIdx(1:archive.NP);
                archive.pop = popAll(bestIdx, :);
                archive.funvalues = archive.funvalues(bestIdx, :);  
            end
            
            % 更新CMA参数
            mu = pop_size / 2;
            weights = log(mu + 1/2) - log(1:mu)';
            mu = floor(mu);
            weights = weights / sum(weights);
            mueff = sum(weights)^2 / sum(weights.^2);
        end
       
        %% CMAES自适应更新
        if Hybridization_flag == 1
            [~, popindex] = sort(fitness);  % 按适应度排序
            xold = xmean;
            xmean = popold(popindex(1:mu), :)' * weights;  % 计算新均值
            
            % 更新进化路径
            ps = (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * invsqrtC * (xmean - xold) / sigma;
            hsig = sum(ps.^2) / (1 - (1 - cs)^(2 * nfes / pop_size)) / variables_no < 2 + 4 / (variables_no + 1);
            pc = (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * (xmean - xold) / sigma;
            
            % 更新协方差矩阵
            artmp = (1 / sigma) * (popold(popindex(1:mu), :)' - repmat(xold, 1, mu));
            C = (1 - c1 - cmu) * C + c1 * (pc * pc' + (1 - hsig) * cc * (2 - cc) * C) + ...
                cmu * artmp * diag(weights) * artmp';
            
            % 更新步长
            sigma = sigma * exp((cs / damps) * (norm(ps) / chiN - 1));
            
            % 特征分解更新
            if nfes - eigeneval > pop_size / (c1 + cmu) / variables_no / 10
                eigeneval = nfes;
                C = triu(C) + triu(C, 1)';  % 强制对称性
                if sum(sum(isnan(C))) > 0 || sum(sum(~isfinite(C))) > 0 || ~isreal(C)
                    Hybridization_flag = 0;
                    continue;
                end
                [B, D] = eig(C);
                D = sqrt(diag(D));
                invsqrtC = B * diag(D.^-1) * B';
            end
        end
    end 
    
    % 最终处理
    bsf_error_val = abs(bsf_fit_var - optimum);
    if bsf_error_val < val_2_reach
        bsf_error_val = 0;
    end
    
    % 确保收敛曲线长度正确
    Conv = Conv(1, 1:max_nfes);
    Conv(end) = bsf_fit_var;
end

% 辅助函数：从目标函数句柄提取CEC2017函数编号
function func_num = get_function_number(fobj)
    func_num = 1;  % 默认值
    try
        func_str = func2str(fobj);
        if contains(func_str, 'cec17_func')
            expr = '\d+';
            match = regexp(func_str, expr, 'match');
            if ~isempty(match)
                func_num = str2double(match{1});
            end
        end
    catch
        func_num = 1;  % 提取失败时使用默认值
    end
end

% 边界约束处理函数
function pop = boundConstraint(pop, popold, lower_bound, upper_bound)
    [pop_size, dim] = size(pop);
    
    % 确保下界和上界是与维度匹配的向量
    if length(lower_bound) == 1
        lower_bound = repmat(lower_bound, 1, dim);
    end
    if length(upper_bound) == 1
        upper_bound = repmat(upper_bound, 1, dim);
    end
    
    % 对每个个体的每个变量进行边界检查和处理
    for i = 1:pop_size
        for j = 1:dim
            if pop(i, j) < lower_bound(j)
                % 反弹策略
                pop(i, j) = lower_bound(j) + (lower_bound(j) - pop(i, j));
                if pop(i, j) > upper_bound(j)
                    pop(i, j) = lower_bound(j);
                end
            elseif pop(i, j) > upper_bound(j)
                % 反弹策略
                pop(i, j) = upper_bound(j) - (pop(i, j) - upper_bound(j));
                if pop(i, j) < lower_bound(j)
                    pop(i, j) = upper_bound(j);
                end
            end
        end
    end
end

% 存档更新函数
function archive = updateArchive(archive, new_individuals, new_fitness)
    if isempty(new_individuals) || isempty(new_fitness)
        return;
    end
    
    % 将新个体添加到存档
    archive.pop = [archive.pop; new_individuals];
    archive.funvalues = [archive.funvalues; new_fitness];
    
    % 如果存档大小超过最大容量，随机删除多余个体
    if size(archive.pop, 1) > archive.NP
        excess = size(archive.pop, 1) - archive.NP;
        remove_idx = randperm(size(archive.pop, 1), excess);
        archive.pop(remove_idx, :) = [];
        archive.funvalues(remove_idx, :) = [];
    end
end

% 生成差分进化所需的随机索引
function [r1, r2] = gnR1R2(pop_size, popAll_size, r0)
    r1 = zeros(pop_size, 1);
    r2 = zeros(pop_size, 1);
    
    for i = 1:pop_size
        % 生成与r0(i)不同的r1(i)
        r1(i) = r0(i);
        while r1(i) == r0(i)
            r1(i) = ceil(rand * pop_size);
        end
        
        % 生成与r0(i)和r1(i)不同的r2(i)
        r2(i) = r0(i);
        while r2(i) == r0(i) || r2(i) == r1(i)
            r2(i) = ceil(rand * popAll_size);
        end
    end
end

