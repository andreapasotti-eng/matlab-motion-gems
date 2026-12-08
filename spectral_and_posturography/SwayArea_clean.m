function S = SwayArea_clean(points, confidence, doPlot)
% SwayArea_clean - Ellisse di confidenza del COP via PCA/covarianza
%
% Sintassi:
%   S = SwayArea_clean(points)
%   S = SwayArea_clean(points, confidence)
%   S = SwayArea_clean(points, confidence, doPlot)
%
% Input:
%   points     : coordinate COP [nframes x 2]
%   confidence : livello di confidenza (default 0.95)
%   doPlot     : logical, se true disegna ellisse e punti (default false)
%
% Output S:
%   .EA, .majorR, .minorR, .majorV, .minorV,
%   .majorAng, .minorAng, .center, .p

    if nargin < 2 || isempty(confidence), confidence = 0.95; end
    if nargin < 3 || isempty(doPlot),     doPlot     = false; end

    % --- PCA sulla matrice di covarianza ---
    mu = mean(points, 1);
    Xc = points - mu;
    C  = cov(Xc);
    [V, D] = eig(C);
    [d, idx] = sort(diag(D), 'descend');
    V = V(:, idx);

    % --- Scala ellisse (chi-quadro 2 gdl: formula chiusa esatta) ---
    k2 = -2 * log(1 - confidence);
    S.majorR   = sqrt(d(1) * k2);
    S.minorR   = sqrt(d(2) * k2);
    S.EA       = pi * S.majorR * S.minorR;
    S.majorV   = V(:,1).';
    S.minorV   = V(:,2).';
    S.majorAng = atan2d(V(2,1), V(1,1));
    S.minorAng = atan2d(V(2,2), V(1,2));
    S.center   = mu;

    % --- Frazione empirica di punti dentro l'ellisse ---
    md2 = sum((Xc / C) .* Xc, 2);
    S.p = mean(md2 <= k2);

    % --- Plot ---
    if doPlot
        % Parametrizzazione ellisse: punti sul cerchio unitario scalati
        % dai semiassi e ruotati dagli autovettori
        t = linspace(0, 2*pi, 200);
        ellipseLocal = [S.majorR * cos(t); S.minorR * sin(t)];   % 2 x N
        ellipseWorld = V * ellipseLocal + mu.';                  % 2 x N

        figure('Name', 'Static COP', 'NumberTitle', 'off');
        hold on; axis equal; grid on; box on;

        % Nuvola punti
        scatter(points(:,1), points(:,2), 12, [0.2 0.6 0.9], ...
                'filled', 'MarkerFaceAlpha', 0.35);

        % Ellisse
        plot(ellipseWorld(1,:), ellipseWorld(2,:), 'k-', 'LineWidth', 1.5);

        % Assi principali (dal centro, lunghezza = semiasse)
        pMajor = mu.' + V(:,1) * S.majorR;
        nMajor = mu.' - V(:,1) * S.majorR;
        pMinor = mu.' + V(:,2) * S.minorR;
        nMinor = mu.' - V(:,2) * S.minorR;
        plot([nMajor(1) pMajor(1)], [nMajor(2) pMajor(2)], 'r-', 'LineWidth', 1.2);
        plot([nMinor(1) pMinor(1)], [nMinor(2) pMinor(2)], 'm-', 'LineWidth', 1.2);

        % Centro
        plot(mu(1), mu(2), 'k+', 'MarkerSize', 10, 'LineWidth', 1.5);

        xlabel('X [mm]'); ylabel('Y [mm]');
        title(sprintf(['Area = %.2f  |  a = %.2f, b = %.2f  |  ', ...
                       'Ang = [%.1f°, %.1f°]  |  p_{emp} = %.1f%%  (conf = %.0f%%)'], ...
                      S.EA, S.majorR, S.minorR, ...
                      S.majorAng, S.minorAng, S.p*100, confidence*100));

        % Margini leggibili
        padX = 0.1 * range(points(:,1));
        padY = 0.1 * range(points(:,2));
        xlim([min(points(:,1))-padX, max(points(:,1))+padX]);
        ylim([min(points(:,2))-padY, max(points(:,2))+padY]);
        hold off;
    end
end