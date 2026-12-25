function out = frame2d(model, analysis, count)
%FRAME2D Small 2D frame solver: statics, linear buckling, frequencies.
%   out = FRAME2D(model) solves the static problem. out.u and out.reactions
%   have one row per node (x, y, rotation); out.ends has one row per member
%   with its local end forces (axial, shear, moment at each end).
%   factors = FRAME2D(model, 'buckling', n) returns the first n load factors.
%   f = FRAME2D(model, 'frequencies', n) returns the first n frequencies in Hz.
%
%   model.nodes     [x y], one row per node
%   model.members   [i j E A I m w strain], one row per member
%                   m: mass per length, w: load along the local y axis,
%                   strain: free (thermal) axial strain
%   model.supports  [node dof displacement], dof 1 = x, 2 = y, 3 = rotation
%   model.loads     [node dof value], may be empty
%
%   Euler-Bernoulli members without shear deformation. Units are up to you,
%   but must be consistent (the checks use kN, m, t and s).

if nargin < 2, analysis = 'static'; end
if nargin < 3, count = 1; end

dofs = 3 * size(model.nodes, 1);
fixed = 3 * (model.supports(:, 1) - 1) + model.supports(:, 2);
free = setdiff(1:dofs, fixed);
K = assemble(@stiffness);

switch analysis
    case 'static'
        out = statics();
    case 'buckling'
        result = statics();
        axial = result.ends(:, 4); % tension positive
        values = eigenvalues(-assemble(@geometric));
        values = values(values > 1e-12 * max(values));
        out = 1 ./ values(1:count);
    case 'frequencies'
        values = eigenvalues(assemble(@mass));
        out = 1 ./ (2 * pi * sqrt(values(1:count)));
    otherwise
        error('frame2d:analysis', 'Unknown analysis: %s', analysis)
end

    function result = statics()
        F = zeros(dofs, 1);
        for k = 1:size(model.loads, 1)
            d = 3 * (model.loads(k, 1) - 1) + model.loads(k, 2);
            F(d) = F(d) + model.loads(k, 3);
        end
        for e = 1:size(model.members, 1)
            [L, T, d] = geometry(e);
            F(d) = F(d) + T' * fixedEnd(e, L);
        end
        u = zeros(dofs, 1);
        u(fixed) = model.supports(:, 3);
        rest = F - K * u;
        u(free) = K(free, free) \ rest(free);
        ends = zeros(size(model.members, 1), 6);
        for e = 1:size(model.members, 1)
            [L, T, d] = geometry(e);
            ends(e, :) = (stiffness(e, L) * T * u(d) - fixedEnd(e, L))';
        end
        result.u = reshape(u, 3, [])';
        result.reactions = reshape(K * u - F, 3, [])';
        result.ends = ends;
    end

    function S = assemble(local)
        S = zeros(dofs);
        for e = 1:size(model.members, 1)
            [L, T, d] = geometry(e);
            S(d, d) = S(d, d) + T' * local(e, L) * T;
        end
    end

    function [L, T, d] = geometry(e)
        i = model.members(e, 1);
        j = model.members(e, 2);
        delta = model.nodes(j, :) - model.nodes(i, :);
        L = norm(delta);
        c = delta(1) / L;
        s = delta(2) / L;
        T = kron(eye(2), [c s 0; -s c 0; 0 0 1]);
        d = [3 * i - (2:-1:0), 3 * j - (2:-1:0)];
    end

    function f = fixedEnd(e, L)
        n = model.members(e, 3) * model.members(e, 4) * model.members(e, 8);
        w = model.members(e, 7);
        f = [-n; w * L / 2; w * L^2 / 12; n; w * L / 2; -w * L^2 / 12];
    end

    function k = stiffness(e, L)
        a = model.members(e, 3) * model.members(e, 4) / L;
        b = model.members(e, 3) * model.members(e, 5) / L^3;
        k = zeros(6);
        k([1 4], [1 4]) = a * [1 -1; -1 1];
        k([2 3 5 6], [2 3 5 6]) = b * [
            12     6*L    -12    6*L
            6*L    4*L^2  -6*L   2*L^2
            -12    -6*L   12     -6*L
            6*L    2*L^2  -6*L   4*L^2];
    end

    function g = geometric(e, L)
        g = zeros(6);
        g([2 3 5 6], [2 3 5 6]) = axial(e) / (30 * L) * [
            36     3*L    -36    3*L
            3*L    4*L^2  -3*L   -L^2
            -36    -3*L   36     -3*L
            3*L    -L^2   -3*L   4*L^2];
    end

    function M = mass(e, L)
        M = zeros(6);
        M([1 4], [1 4]) = [140 70; 70 140];
        M([2 3 5 6], [2 3 5 6]) = [
            156    22*L    54     -13*L
            22*L   4*L^2   13*L   -3*L^2
            54     13*L    156    -22*L
            -13*L  -3*L^2  -22*L  4*L^2];
        M = model.members(e, 6) * L / 420 * M;
    end

    function values = eigenvalues(B)
        % Values mu of B v = mu K v, largest first
        R = chol(K(free, free));
        S = R' \ B(free, free) / R;
        values = sort(eig((S + S') / 2), 'descend');
    end
end
