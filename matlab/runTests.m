% Every computed value must match its exact value within 0.1 percent.
results = structuralChecks();
assert(size(results, 1) == 23)
difference = abs(cell2mat(results(:, 5)) ./ cell2mat(results(:, 4)) - 1);
assert(all(difference < 1e-3))
disp('All 23 values match.')
