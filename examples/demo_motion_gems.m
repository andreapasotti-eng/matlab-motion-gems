function demo_motion_gems()
%DEMO_MOTION_GEMS Showcase of standalone motion-analysis utilities on synthetic data.
%   Compatible with both MATLAB and GNU Octave.
%   Exercises core utilities without any clinical data:
%     1. D'Amico & Ferrigno (1990) adaptive biomechanical filter + FFT derivatives
%     2. SwayArea_clean (PCA/chi-square COP 95% confidence ellipse)
%     3. triangleThreshold (geometric automatic thresholding)
%     4. DetectAndLocateTurns_robust (180-deg turn detection when Signal toolbox present)

    if exist('OCTAVE_VERSION', 'builtin')
        try, pkg load signal; catch, end
        try, pkg load statistics; catch, end
    end

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(thisDir);
    addpath(genpath(repoRoot));

    docsDir = fullfile(repoRoot, 'docs');
    if ~exist(docsDir, 'dir'), mkdir(docsDir); end

    randn('seed', 101); %#ok<RAND>

    %% 1. D'Amico-Ferrigno Adaptive Filter + FFT Derivative
    fs1 = 100;
    t1 = (0:1/fs1:4)';
    cleanWave = 0.08 * sin(2 * pi * 1.2 * t1) + 0.025 * sin(2 * pi * 3.1 * t1);
    noisyWave = cleanWave + 0.008 * randn(size(t1));
    [sFilt, velDF, ~, Fu] = damico_ferrigno_filter_2(noisyWave, fs1);
    sFilt = sFilt(:); velDF = velDF(:);
    [velFFT, ~] = fft_deriv(sFilt, fs1);
    velFFT = velFFT(:);
    rmseFilt = sqrt(mean((sFilt - cleanWave).^2));
    assert(rmseFilt < 0.005, 'D''Amico-Ferrigno RMSE unexpectedly high: %.4f', rmseFilt);
    fprintf('[PASS] damico_ferrigno_filter_2 + fft_deriv (Fu=%.1f Hz, RMSE=%.2f mm, diff=%.2e)\n', ...
        Fu, rmseFilt * 1000, max(abs(velDF - velFFT)));

    %% 2. SwayArea_clean (95% Confidence Ellipse)
    theta = deg2rad(28);
    R = [cos(theta), -sin(theta); sin(theta), cos(theta)];
    rawPts = [18 * randn(1200, 1), 6 * randn(1200, 1)];
    copPts = rawPts * R';
    swayOut = SwayArea_clean(copPts, 0.95, false);
    assert(swayOut.EA > 500, 'Expected substantial COP ellipse area.');
    fprintf('[PASS] SwayArea_clean (EA=%.1f mm^2, empirical containment=%.3f)\n', swayOut.EA, swayOut.p);

    %% 3. Geometric Triangle Thresholding
    xTri = linspace(0, 10, 400);
    yTri = exp(-0.8 * xTri) + 0.015 * sin(3 * xTri);
    [thrIdx, thrVal] = triangleThreshold(yTri, xTri, false);
    assert(thrVal > 0 && thrVal < 10, 'Expected valid triangle threshold.');
    fprintf('[PASS] triangleThreshold (thr=%.3f @ idx=%d)\n', thrVal, thrIdx);

    %% 4. Optional Signal-Processing Gem: DetectAndLocateTurns_robust
    hasSig = (exist('butter', 'file') ~= 0) && (exist('findpeaks', 'file') ~= 0);
    turns = [];
    if hasSig
        fs3 = 128;
        t3 = (0:1/fs3:22)';
        gyroYaw = 0.04 * randn(size(t3));
        gyroYaw = gyroYaw + 2.8 * exp(-0.5 * ((t3 - 6.5) / 0.45).^2);
        gyroYaw = gyroYaw - 2.8 * exp(-0.5 * ((t3 - 15.5) / 0.45).^2);
        turns = DetectAndLocateTurns_robust(gyroYaw);
        assert(size(turns, 1) >= 2, 'Expected 2 detected turns, got %d.', size(turns, 1));
        fprintf('[PASS] DetectAndLocateTurns_robust (%d turns detected)\n', size(turns, 1));
    else
        fprintf('[SKIP] DetectAndLocateTurns_robust (Signal Processing butter/findpeaks not installed)\n');
    end

    %% Export Showcase Figure (when graphics backend supports offscreen export)
    try
        fig = figure('Visible', 'off', 'Position', [100, 100, 1180, 760], 'Color', 'w');

        subplot(2, 2, 1);
        plot(t1, noisyWave * 100, 'Color', [0.75, 0.75, 0.75], 'LineWidth', 1.0); hold on;
        plot(t1, cleanWave * 100, 'k--', 'LineWidth', 1.4);
        plot(t1, sFilt * 100, 'Color', [0.12, 0.48, 0.75], 'LineWidth', 2.0);
        grid on;
        xlabel('Time (s)'); ylabel('Displacement (cm)');
        title(sprintf('D''Amico-Ferrigno Filter (F_u=%.1f Hz, RMSE=%.2f mm)', Fu, rmseFilt * 1000));
        legend({'Noisy', 'Ground Truth', 'Filtered'}, 'Location', 'best');

        subplot(2, 2, 2);
        plot(copPts(:, 1), copPts(:, 2), '.', 'Color', [0.55, 0.7, 0.85], 'MarkerSize', 4); hold on;
        phi = linspace(0, 2 * pi, 200);
        ell = bsxfun(@plus, swayOut.center', swayOut.majorR * swayOut.majorV' * cos(phi) ...
                                           + swayOut.minorR * swayOut.minorV' * sin(phi));
        plot(ell(1, :), ell(2, :), 'r-', 'LineWidth', 2.2);
        axis equal; grid on;
        xlabel('ML (mm)'); ylabel('AP (mm)');
        title(sprintf('SwayArea\\_clean 95%% Ellipse (Area=%.1f mm^2)', swayOut.EA));

        if hasSig
            subplot(2, 2, 3);
            plot(t3, rad2deg(gyroYaw), 'Color', [0.2, 0.45, 0.7], 'LineWidth', 1.3); hold on;
            yl3 = [min(rad2deg(gyroYaw)) * 1.1, max(rad2deg(gyroYaw)) * 1.1];
            for rIdx = 1:size(turns, 1)
                sI = turns(rIdx, 1); eI = turns(rIdx, 2);
                xs = [t3(sI), t3(eI), t3(eI), t3(sI)];
                ys = [yl3(1), yl3(1), yl3(2), yl3(2)];
                hP = patch(xs, ys, [0.95, 0.65, 0.2], 'EdgeColor', 'none');
                set(hP, 'FaceAlpha', 0.25);
            end
            ylim(yl3); grid on;
            xlabel('Time (s)'); ylabel('Yaw Rate (deg/s)');
            title(sprintf('DetectAndLocateTurns\\_robust (%d turns)', size(turns, 1)));
        end

        subplot(2, 2, 4);
        plot(xTri, yTri, 'b-', 'LineWidth', 2); hold on;
        [~, pkI] = max(yTri);
        plot([xTri(pkI), xTri(end)], [yTri(pkI), yTri(end)], 'k--', 'LineWidth', 1.2);
        plot([thrVal, thrVal], [0, max(yTri) * 1.05], 'r--', 'LineWidth', 1.8);
        plot(thrVal, yTri(thrIdx), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
        grid on;
        xlabel('x'); ylabel('Signal / Density');
        title(sprintf('Triangle Thresholding (thr=%.2f)', thrVal));

        outImg = fullfile(docsDir, 'demo_motion_gems.png');
        saveFigurePng(fig, outImg);
        close(fig);
        fprintf('Demo exported: %s\n', outImg);
    catch err
        fprintf('Note: Skipping PNG export in headless environment (%s).\n', err.message);
    end
end

function saveFigurePng(fig, outPath)
    if exist('exportgraphics', 'file')
        exportgraphics(fig, outPath, 'Resolution', 150);
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, outPath, '-dpng', '-r150');
    end
end
