function results = structuralChecks()
%STRUCTURALCHECKS Twelve small structures with exact answers.
%   Build each structure in your own software and compare its result with the
%   exact value printed here. The column "frame2d" is the result of the small
%   solver in frame2d.m. Every member is an IPE 300 in steel, bending about
%   its strong axis. Units: kN, m, t, s.
%
%   results = STRUCTURALCHECKS() also returns the values: number, structure,
%   quantity, exact value and computed value, one row per check.

E = 200e6; % kN/m2
A = 53.8e-4; % m2
I = 8356e-8; % m4
M = 0.0422; % t/m, the mass of the section only
L = 6; % m, span
H = 4; % m, column height
W = 10; % kN/m
P = 20; % kN
N = 8; % members per span
mid = N / 2 + 1;
last = N + 1;
results = {};

% 1. Simple beam, uniform load
r = frame2d(chain([0 0], [L 0], N, 'xy', 'y', 0, -W, 0));
title = 'Simple beam, uniform load';
add(1, title, 'Midspan deflection (mm)', 5 * W * L^4 / (384 * E * I) * 1e3, -r.u(mid, 2) * 1e3)
add(1, title, 'Midspan moment (kN m)', W * L^2 / 8, abs(r.ends(mid, 3)))

% 2. Cantilever, tip load
s = chain([0 0], [L 0], N, 'xyr', '', 0, 0, 0);
s.loads = [last 2 -P];
r = frame2d(s);
title = 'Cantilever, tip load';
add(2, title, 'Tip deflection (mm)', P * L^3 / (3 * E * I) * 1e3, -r.u(last, 2) * 1e3)
add(2, title, 'Fixed-end moment (kN m)', P * L, r.reactions(1, 3))

% 3. Fixed beam, uniform load
r = frame2d(chain([0 0], [L 0], N, 'xyr', 'xyr', 0, -W, 0));
title = 'Fixed beam, uniform load';
add(3, title, 'Midspan deflection (mm)', W * L^4 / (384 * E * I) * 1e3, -r.u(mid, 2) * 1e3)
add(3, title, 'End moment (kN m)', W * L^2 / 12, r.reactions(1, 3))

% 4. Propped cantilever, uniform load
r = frame2d(chain([0 0], [L 0], N, 'xyr', 'y', 0, -W, 0));
title = 'Propped cantilever, uniform load';
add(4, title, 'Reaction at the roller (kN)', 3 * W * L / 8, r.reactions(last, 2))
add(4, title, 'Fixed-end moment (kN m)', W * L^2 / 8, r.reactions(1, 3))

% 5. Two equal spans, uniform load
s = chain([0 0], [2 * L 0], 2 * N, 'xy', 'y', 0, -W, 0);
s.supports(end + 1, :) = [last 2 0];
r = frame2d(s);
title = 'Two equal spans, uniform load';
add(5, title, 'Middle reaction (kN)', 5 * W * L / 4, r.reactions(last, 2))
add(5, title, 'Moment over the middle support (kN m)', W * L^2 / 8, abs(r.ends(last, 3)))

% 6. Fixed beam, one end settles 10 mm
s = chain([0 0], [L 0], N, 'xyr', 'xyr', 0, 0, 0);
s.supports(s.supports(:, 1) == last & s.supports(:, 2) == 2, 3) = -0.010;
r = frame2d(s);
add(6, 'Fixed beam, 10 mm settlement of one end', 'End moment (kN m)', ...
    6 * E * I * 0.010 / L^2, abs(r.reactions(1, 3)))

% 7. Bar fixed at both ends, heated by 30 K
r = frame2d(chain([0 0], [L 0], N, 'xyr', 'xyr', 0, 0, 1.2e-5 * 30));
add(7, 'Bar fixed at both ends, heated by 30 K', 'Axial compression (kN)', ...
    E * A * 1.2e-5 * 30, r.reactions(1, 1))

% 8. Portal frame, side load at beam level (the formula ignores axial strain)
rigid = [E, 1e4 * A, I, 0, 0, 0];
s = struct('nodes', [0 0; 0 H; L H; L 0], ...
    'members', [1 2 rigid; 2 3 rigid; 3 4 rigid], ...
    'supports', [1 1 0; 1 2 0; 1 3 0; 4 1 0; 4 2 0; 4 3 0], 'loads', [2 1 P]);
r = frame2d(s);
k = H / L;
title = 'Portal frame, side load at beam level';
add(8, title, 'Base moment (kN m)', P * H / 2 * (3 * k + 1) / (6 * k + 1), r.reactions(1, 3))
add(8, title, 'Sway at beam level (mm)', ...
    P * H^3 / (12 * E * I) * (3 * k + 2) / (6 * k + 1) * 1e3, r.u(2, 1) * 1e3)

% 9. Two-bar truss: the bars carry no moment, so all rotations are removed
bar = [E, A, 0, 0, 0, 0];
s = struct('nodes', [-3 4; 3 4; 0 0], 'members', [1 3 bar; 2 3 bar], ...
    'supports', [1 1 0; 1 2 0; 1 3 0; 2 1 0; 2 2 0; 2 3 0; 3 3 0], 'loads', [3 2 -P]);
r = frame2d(s);
title = 'Two-bar truss, vertical load';
add(9, title, 'Bar tension (kN)', P / (2 * 0.8), r.ends(1, 4))
add(9, title, 'Joint deflection (mm)', P * 5 / (2 * E * A * 0.8^2) * 1e3, -r.u(3, 2) * 1e3)

% 10. Column buckling
cases = {'pinned-pinned', 'xy', 'x', pi^2
    'fixed-free', 'xyr', '', pi^2 / 4
    'fixed-pinned', 'xyr', 'x', 4.493409458^2
    'fixed-fixed', 'xyr', 'xr', 4 * pi^2};
for c = 1:4
    s = chain([0 0], [0 H], N, cases{c, 2}, cases{c, 3}, 0, 0, 0);
    s.loads = [last 2 -1];
    add(10, 'Column buckling', ['Critical load, ' cases{c, 1} ' (kN)'], ...
        cases{c, 4} * E * I / H^2, frame2d(s, 'buckling'))
end

% 11. Simple beam, natural frequencies
f = frame2d(chain([0 0], [L 0], N, 'xy', 'y', M, 0, 0), 'frequencies', 2);
for mode = 1:2
    add(11, 'Simple beam, natural frequencies', ...
        sprintf('Frequency of bending mode %d (Hz)', mode), ...
        (mode * pi)^2 / (2 * pi) * sqrt(E * I / (M * L^4)), f(mode))
end

% 12. Cantilever column, natural frequency
f = frame2d(chain([0 0], [0 H], N, 'xyr', '', M, 0, 0), 'frequencies');
add(12, 'Cantilever column, natural frequency', 'First frequency (Hz)', ...
    1.875104069^2 / (2 * pi) * sqrt(E * I / (M * H^4)), f)

fprintf('%3s  %-41s %-39s %10s %10s %8s\n', '#', 'Structure', 'Result', 'Exact', 'frame2d', 'Diff %')
for row = 1:size(results, 1)
    [number, title, quantity, exact, computed] = results{row, :};
    fprintf('%3d  %-41s %-39s %10.5g %10.5g %8.3f\n', number, title, quantity, ...
        exact, computed, 100 * abs(computed / exact - 1))
end
if nargout == 0, clear results, end

    function add(number, structure, quantity, exact, computed)
        results(end + 1, :) = {number, structure, quantity, exact, computed};
    end

    function s = chain(first, final, n, fixFirst, fixFinal, m, w, strain)
        % Straight line of n members. The fix arguments hold any of x, y, r.
        t = (0:n)' / n;
        s.nodes = (1 - t) * first + t * final;
        s.members = [(1:n)', (2:n + 1)', repmat([E, A, I, m, w, strain], n, 1)];
        [~, a] = ismember(fixFirst, 'xyr');
        [~, b] = ismember(fixFinal, 'xyr');
        s.supports = [ones(numel(a), 1), a(:), zeros(numel(a), 1)
            (n + 1) * ones(numel(b), 1), b(:), zeros(numel(b), 1)];
        s.loads = zeros(0, 3);
    end
end
