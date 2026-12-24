function [iterationCost, trialCost] = softmin_work_cost(M, K)
% SOFTMIN_WORK_COST Table 3 counts real additions and multiplications.
% An iteration includes two products by H and one by H'. Each Armijo
% trial includes one product by H. Both costs include the scalar work.
costH = 8*K*M - 2*K;
costHermitian = 8*K*M - 2*M;
iterationCost = 2*costH + costHermitian + (5*K + 1) + (2*K + 26*M - 4);
trialCost = costH + (5*K + 1) + (8*M - 1);
end
