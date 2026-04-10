function [bsf_fit_var, bsf_solution, Conv1] = LSHADE_SPACMA(pop_size, max_iter, lower_bound, upper_bound, variables_no, fobj)
    % 统一接口的LSHADE-SPACMA算法
    % 接口：[bsf_fit_var, bsf_solution, Conv1] = LSHADE_SPACMA(pop_size, max_iter, lower_bound, upper_bound, variables_no, fobj)
    
    %% 1. 参数初始化与接口映射
    dim = variables_no;                  % 决策变量维度
    max_nfes =  max_iter;      % 最大函数评估次数
    L_Rate = 0.80;                       % 学习率
    FES = 0;                             % 函数评估计数器

    % 处理边界条件（确保为1×dim向量）
    if length(lower_bound) == 1
        lower_bound = lower_bound * ones(1, dim);
    elseif length(lower_bound) ~= dim
        error('lower_bound维度需为1或与variables_no（%d）一致', dim);
    end
    if length(upper_bound) == 1
        upper_bound = upper_bound * ones(1, dim);
    elseif length(upper_bound) ~= dim
        error('upper_bound维度需为1或与variables_no（%d）一致', dim);
    end
    lu = [lower_bound; upper_bound];      % 边界矩阵

    % 初始化收敛曲线
    Conv1 = inf(max_iter, 1);


    %% 2. 算法核心参数设置
    p_best_rate = 0.11;                  % 精英个体比例
    arc_rate = 1.4;                      % 存档大小比例
    memory_size = 5;                     % 记忆库大小
    max_pop_size = pop_size;             % 最大种群大小
    min_pop_size = 4;                    % 最小种群大小
    First_calss_percentage = 0.5;        % 初始LSHADE策略比例
    Hybridization_flag = 1;              % 混合策略开关（1=启用CMAES）


    %% 3. 种群与全局最优初始化
    % 初始化种群（边界内随机生成）
    popold = repmat(lower_bound, max_pop_size, 1) + ...
        rand(max_pop_size, dim) .* repmat(upper_bound - lower_bound, max_pop_size, 1);
    pop = popold;  % 当前种群

    % 初始化全局最优结构体
    bsf_solution.Cost = inf;             % 最优适应度
    bsf_solution.Position = zeros(1, dim);% 最优位置
    bsf_solution.Iteration = 0;          % 最优解迭代次数
    bsf_solution.FES = 0;                % 最优解函数评估次数

    % 计算初始种群适应度并更新全局最优
    fitness = inf(max_pop_size, 1);
    for i = 1 : max_pop_size
        fitness(i) = fobj(pop(i, :));    % 调用目标函数
        FES = FES + 1;

        % 更新全局最优（检查有效性）
        if fitness(i) < bsf_solution.Cost && isreal(pop(i, :)) && ...
           sum(isnan(pop(i, :))) == 0 && min(pop(i, :)) >= lower_bound(1) && max(pop(i, :)) <= upper_bound(1)
            bsf_solution.Cost = fitness(i);
            bsf_solution.Position = pop(i, :);
            bsf_solution.FES = FES;
        end

        % 提前终止判断
        if FES >= max_nfes
            break;
        end
    end
    Conv1(1) = bsf_solution.Cost;        % 记录初始最优适应度


    %% 4. 记忆库与存档初始化
    % SF（缩放因子）与CR（交叉率）记忆库
    memory_sf = 0.5 .* ones(memory_size, 1);
    memory_cr = 0.5 .* ones(memory_size, 1);
    memory_pos = 1;  % 记忆库更新位置

    % 存档初始化（存储被替换的父代个体）
    archive.NP = arc_rate * max_pop_size;  % 存档最大容量
    archive.pop = zeros(0, dim);           % 存档个体位置
    archive.funvalues = zeros(0, 1);       % 存档个体适应度

    % 混合策略比例记忆库
    memory_1st_class_percentage = First_calss_percentage .* ones(memory_size, 1);


    %% 5. CMAES参数初始化
    sigma = 0.5;                          % 步长
    xmean = rand(dim, 1);                 % 均值向量
    mu = max_pop_size / 2;                % 父代数量
    weights = log(mu + 1/2) - log(1:mu)'; % 重组权重
    mu = floor(mu);
    weights = weights / sum(weights);     % 权重归一化
    mueff = sum(weights)^2 / sum(weights.^2);  % 权重有效性

    % CMAES自适应控制参数
    cc = (4 + mueff/dim) / (dim + 4 + 2*mueff/dim);
    cs = (mueff + 2) / (dim + mueff + 5);
    c1 = 2 / ((dim + 1.3)^2 + mueff);
    cmu = min(1 - c1, 2 * (mueff - 2 + 1/mueff) / ((dim + 2)^2 + mueff));
    damps = 1 + 2*max(0, sqrt((mueff - 1)/(dim + 1)) - 1) + cs;

    % CMAES动态参数
    pc = zeros(dim, 1);         % 协方差矩阵进化路径
    ps = zeros(dim, 1);         % 步长进化路径
    B = eye(dim, dim);          % 特征向量矩阵
    D = ones(dim, 1);           % 特征值平方根
    C = B * diag(D.^2) * B';    % 协方差矩阵
    invsqrtC = B * diag(D.^-1) * B';  % 协方差矩阵逆平方根
    eigeneval = 0;              % 特征分解计数器
    chiN = dim^0.5 * (1 - 1/(4*dim) + 1/(21*dim^2));  % 正态分布期望范数


    %% 6. 主迭代循环
    current_pop_size = max_pop_size;
    for iter = 1 : max_iter
        if FES >= max_nfes
            Conv1(iter:max_iter) = bsf_solution.Cost;  % 填充剩余迭代的最优值
            break;
        end

        pop = popold;  % 当前种群 = 上一轮父代种群

        % 6.1 排序与记忆库参数选择
        [~, sorted_index] = sort(fitness, 'ascend');  % 适应度升序排序
        mem_rand_index = ceil(memory_size * rand(current_pop_size, 1));  % 随机记忆库索引
        mu_sf = memory_sf(mem_rand_index);  % 记忆库SF均值
        mu_cr = memory_cr(mem_rand_index);  % 记忆库CR均值
        mem_rand_ratio = rand(current_pop_size, 1);  % 混合策略选择概率


        % 6.2 生成交叉率（CR）与缩放因子（SF）
        % 生成CR（正态分布，限制在[0,1]）
        cr = normrnd(mu_cr, 0.1);
        cr(mu_cr == -1) = 0;  % 记忆库中CR=-1时强制设0
        cr = min(cr, 1);      % 上限1
        cr = max(cr, 0);      % 下限0

        % 生成SF（前半迭代固定范围，后半自适应）- 确保为列向量
        if FES <= max_nfes / 2
            sf = 0.45 + 0.1 * rand(current_pop_size, 1);  % 列向量
            pos = sf <= 0;
            while ~isempty(pos)  % 确保SF>0
                % 修复：生成列向量以匹配sf的维度
                sf(pos) = 0.45 + 0.1 * rand(sum(pos), 1);
                pos = sf <= 0;
            end
        else
            sf = mu_sf + 0.1 * tan(pi * (rand(current_pop_size, 1) - 0.5));  % 列向量
            pos = sf <= 0;
            while ~isempty(pos)  % 确保SF>0
                % 修复：生成列向量以匹配sf的维度
                sf(pos) = mu_sf(pos) + 0.1 * tan(pi * (rand(sum(pos), 1) - 0.5));
                pos = sf <= 0;
            end
        end
        sf = min(sf, 1);  % SF上限1


        % 6.3 混合策略选择（LSHADE vs CMAES）
        Class_Select_Index = (memory_1st_class_percentage(mem_rand_index) >= mem_rand_ratio);
        if Hybridization_flag == 0
            Class_Select_Index = true(current_pop_size, 1);  % 禁用CMAES，全用LSHADE
        end


        % 6.4 生成变异向量（vi）
        r0 = 1 : current_pop_size;  % 个体索引
        popAll = [pop; archive.pop];  % 合并当前种群与存档
        [r1, r2] = gnR1R2(current_pop_size, size(popAll, 1), r0);  % 生成不重复随机索引

        % 选择精英个体pbest（从top-p_best_rate%个体中随机选）
        pNP = max(round(p_best_rate * current_pop_size), 2);  % 至少2个精英
        randindex = ceil(rand(1, current_pop_size) .* pNP);   % 随机索引（1~pNP）
        randindex = max(1, randindex);                        % 避免索引0
        pbest = pop(sorted_index(randindex), :);              % 精英个体集合

        % 初始化变异向量vi
        vi = zeros(current_pop_size, dim);

        % 6.4.1 LSHADE变异（第一类策略）
        if sum(Class_Select_Index) ~= 0
            vi(Class_Select_Index, :) = pop(Class_Select_Index, :) + ...
                sf(Class_Select_Index, ones(1, dim)) .* (pbest(Class_Select_Index, :) - pop(Class_Select_Index, :) + ...
                pop(r1(Class_Select_Index), :) - popAll(r2(Class_Select_Index), :));
        end

        % 6.4.2 CMAES变异（第二类策略）
        if sum(~Class_Select_Index) ~= 0
            temp = zeros(dim, sum(~Class_Select_Index));
            for k = 1 : sum(~Class_Select_Index)
                temp(:, k) = xmean + sigma * B * (D .* randn(dim, 1));  % CMAES变异公式
            end
            vi(~Class_Select_Index, :) = temp';  % 转为行向量（匹配种群格式）
        end

        % 检查vi有效性（含非实数则禁用CMAES）
        if ~isreal(vi)
            Hybridization_flag = 0;
            continue;
        end

        % 边界约束处理
        vi = boundConstraint(vi, pop, lu);


        % 6.5 交叉操作（生成试验个体ui）
        % 二项式交叉掩码（mask=true：保留父代值；false：替换为变异值）
        mask = rand(current_pop_size, dim) > cr(:, ones(1, dim));
        % 确保每个个体至少1个维度交叉
        rows = (1 : current_pop_size)';
        cols = floor(rand(current_pop_size, 1) * dim) + 1;
        jrand = sub2ind([current_pop_size, dim], rows, cols);
        mask(jrand) = false;

        % 生成试验个体ui
        ui = vi;
        ui(mask) = pop(mask);  % 掩码为true的位置保留父代值


        % 6.6 评估试验个体与更新全局最优
        children_fitness = inf(current_pop_size, 1);
        for i = 1 : current_pop_size
            children_fitness(i) = fobj(ui(i, :));  % 评估试验个体
            FES = FES + 1;

            % 更新全局最优（检查有效性）
            if children_fitness(i) < bsf_solution.Cost && isreal(ui(i, :)) && ...
               sum(isnan(ui(i, :))) == 0 && min(ui(i, :)) >= lower_bound(1) && max(ui(i, :)) <= upper_bound(1)
                bsf_solution.Cost = children_fitness(i);
                bsf_solution.Position = ui(i, :);
                bsf_solution.Iteration = iter;
                bsf_solution.FES = FES;
            end

            % 提前终止
            if FES >= max_nfes
                break;
            end
        end
        if FES >= max_nfes
            Conv1(iter) = bsf_solution.Cost;
            break;
        end


        % 6.7 选择操作与存档更新
        dif = abs(fitness - children_fitness);  % 适应度差异
        % 选择更优个体（Child_is_better_index=2表示试验个体更优）
        [fitness, Child_is_better_index] = min([fitness, children_fitness], [], 2);

        % 更新存档（加入被替换的父代个体）
        archive = updateArchive(archive, pop(Child_is_better_index == 2, :), fitness(Child_is_better_index == 2));

        % 更新父代种群
        popold(Child_is_better_index == 2, :) = ui(Child_is_better_index == 2, :);


        % 6.8 记忆库更新
        success_idx = (Child_is_better_index == 2);  % 试验个体更优的索引
        if sum(success_idx) > 0
            goodCR = cr(success_idx);
            goodF = sf(success_idx);
            dif_val = dif(success_idx);

            % 计算权重（基于适应度改进量）
            sum_dif = sum(dif_val);
            if sum_dif == 0
                weight = ones(size(dif_val));
            else
                weight = dif_val / sum_dif;
            end

            % 更新SF记忆库
            memory_sf(memory_pos) = (weight' * (goodF .^ 2)) / (weight' * goodF);

            % 更新CR记忆库
            if max(goodCR) == 0 || memory_cr(memory_pos) == -1
                memory_cr(memory_pos) = -1;
            else
                memory_cr(memory_pos) = (weight' * (goodCR .^ 2)) / (weight' * goodCR);
            end

            % 更新混合策略比例（仅激活时）
            if Hybridization_flag == 1
                success_idx1 = success_idx & Class_Select_Index;  % 第一类成功索引
                success_idx2 = success_idx & ~Class_Select_Index; % 第二类成功索引
                dif1 = sum(dif(success_idx1));
                dif2 = sum(dif(success_idx2));

                if (dif1 + dif2) > 0
                    memory_1st_class_percentage(memory_pos) = ...
                        memory_1st_class_percentage(memory_pos) * L_Rate + ...
                        (1 - L_Rate) * (dif1 / (dif1 + dif2));
                    memory_1st_class_percentage(memory_pos) = min(max(memory_1st_class_percentage(memory_pos), 0.2), 0.8);
                end
            end

            % 移动记忆库更新位置
            memory_pos = memory_pos + 1;
            if memory_pos > memory_size
                memory_pos = 1;
            end
        end


        % 6.9 动态调整种群大小
        plan_pop_size = round((((min_pop_size - max_pop_size) / max_nfes) * FES) + max_pop_size);
        if current_pop_size > plan_pop_size
            reduction_ind_num = current_pop_size - plan_pop_size;
            % 确保种群不小于最小规模
            if current_pop_size - reduction_ind_num < min_pop_size
                reduction_ind_num = current_pop_size - min_pop_size;
            end

            % 缩减种群（移除适应度最差的个体）
            current_pop_size = current_pop_size - reduction_ind_num;
            [~, sorted_fitness_idx] = sort(fitness, 'ascend');  % 升序排序（小=优）
            worst_idx = sorted_fitness_idx(end - reduction_ind_num + 1 : end);  % 最差个体索引

            % 移除最差个体
            popold(worst_idx, :) = [];
            pop(worst_idx, :) = [];
            fitness(worst_idx, :) = [];
            Child_is_better_index(worst_idx, :) = [];

            % 调整存档大小
            archive.NP = round(arc_rate * current_pop_size);
            if size(archive.pop, 1) > archive.NP
                rndpos = randperm(size(archive.pop, 1));
                archive.pop = archive.pop(rndpos(1 : archive.NP), :);
                archive.funvalues = archive.funvalues(rndpos(1 : archive.NP));
            end

            % 更新CMAES参数（适应新种群大小）
            mu = current_pop_size / 2;
            weights = log(mu + 1/2) - log(1:mu)';
            mu = floor(mu);
            weights = weights / sum(weights);
            mueff = sum(weights)^2 / sum(weights.^2);
        end


        % 6.10 CMAES参数自适应更新
        if Hybridization_flag == 1
            % 按适应度排序并计算新均值
            [~, popindex] = sort(fitness);  % 升序排序（最小化问题）
            xold = xmean;
            xmean = popold(popindex(1:mu), :)' * weights;  % 加权重组生成新均值

            % 更新进化路径
            ps = (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * invsqrtC * (xmean - xold) / sigma;
            hsig = sum(ps.^2) / (1 - (1 - cs)^(2 * FES / current_pop_size)) / dim < 2 + 4 / (dim + 1);
            pc = (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * (xmean - xold) / sigma;

            % 更新协方差矩阵C
            artmp = (1 / sigma) * (popold(popindex(1:mu), :)' - repmat(xold, 1, mu));  % 差异向量
            C = (1 - c1 - cmu) * C ...
                + c1 * (pc * pc' + (1 - hsig) * cc * (2 - cc) * C) ...
                + cmu * artmp * diag(weights) * artmp';

            % 更新步长sigma
            sigma = sigma * exp((cs / damps) * (norm(ps) / chiN - 1));

            % 更新特征向量与特征值（定期）
            if FES - eigeneval > current_pop_size / (c1 + cmu) / dim / 10
                eigeneval = FES;
                C = triu(C) + triu(C, 1)';  % 确保对称性

                % 检查C的有效性（无效则禁用CMAES）
                if sum(sum(isnan(C))) > 0 || sum(sum(~isfinite(C))) > 0 || ~isreal(C)
                    Hybridization_flag = 0;
                    continue;
                end

                [B, D] = eig(C);         % 特征分解
                D = sqrt(diag(D));       % 特征值平方根
                invsqrtC = B * diag(D.^-1) * B';  % 更新逆平方根
            end
        end


        % 记录当前迭代最优适应度
        Conv1(iter) = bsf_solution.Cost;

        % 显示迭代信息
        % fprintf('迭代 %d: 最优适应度 = %.6e\n', iter, bsf_solution.Cost);
    end


    %% 7. 输出结果
    bsf_fit_var = bsf_solution.Cost;  % 最优适应度值
end


%% 辅助函数1：更新存档
function archive = updateArchive(archive, pop, funvalue)
    % 更新存档：添加新个体→去重→保持容量
    if archive.NP == 0, return; end
    if size(pop, 1) ~= size(funvalue, 1)
        error('存档更新：个体数与适应度值数不匹配');
    end

    % 合并存档与新个体
    popAll = [archive.pop; pop];
    funvalues = [archive.funvalues; funvalue];

    % 去重
    [~, IX] = unique(popAll, 'rows');
    popAll = popAll(IX, :);
    funvalues = funvalues(IX, :);

    % 若超过容量，随机保留
    if size(popAll, 1) <= archive.NP
        archive.pop = popAll;
        archive.funvalues = funvalues;
    else
        rndpos = randperm(size(popAll, 1));
        rndpos = rndpos(1 : archive.NP);
        archive.pop = popAll(rndpos, :);
        archive.funvalues = funvalues(rndpos, :);
    end
end


%% 辅助函数2：边界约束处理
function vi = boundConstraint(vi, pop, lu)
    % 越界值处理：设为父代值与边界的中点
    [NP, D] = size(pop);  % 种群大小与维度
    xl = repmat(lu(1, :), NP, 1);  % 下界矩阵
    xu = repmat(lu(2, :), NP, 1);  % 上界矩阵

    % 下界处理
    pos = vi < xl;
    vi(pos) = (pop(pos) + xl(pos)) / 2;

    % 上界处理
    pos = vi > xu;
    vi(pos) = (pop(pos) + xu(pos)) / 2;
end


%% 辅助函数3：生成不重复随机索引r1和r2
function [r1, r2] = gnR1R2(NP1, NP2, r0)
    % r1: 从1~NP1中选择，与r0不重复
    % r2: 从1~NP2中选择，与r0和r1不重复
    NP0 = length(r0);
    r1 = floor(rand(1, NP0) * NP1) + 1;

    % 确保r1与r0不重复
    for i = 1 : 99999999
        pos = (r1 == r0);
        if sum(pos) == 0, break; end
        r1(pos) = floor(rand(1, sum(pos)) * NP1) + 1;
        if i > 1000, error('无法生成有效r1'); end
    end

    % 生成r2并确保与r0、r1不重复
    r2 = floor(rand(1, NP0) * NP2) + 1;
    for i = 1 : 99999999
        pos = ((r2 == r1) | (r2 == r0));
        if sum(pos) == 0, break; end
        r2(pos) = floor(rand(1, sum(pos)) * NP2) + 1;
        if i > 1000, error('无法生成有效r2'); end
    end
end
