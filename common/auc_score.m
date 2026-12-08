function a = auc_score(score, label)
%AUC_SCORE  Area under the ROC curve (Mann-Whitney with average ranks for ties); label logical.
score = score(:);  label = logical(label(:));
[s, idx] = sort(score);  n = numel(s);  r = zeros(n, 1);
i = 1;
while i <= n
    j = i;
    while j < n && s(j + 1) == s(i), j = j + 1; end
    r(idx(i:j)) = (i + j) / 2;  i = j + 1;
end
n1 = sum(label);  n0 = n - n1;
a = (sum(r(label)) - n1 * (n1 + 1) / 2) / (n1 * n0);
end
