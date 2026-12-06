function R = VoiceSecureSystem(mode, varargin)
%VOICESECURESYSTEM  Voice-Based Secure Access System using DSP  (EEE 312 CEP)
%
%   ONE FILE = GUI + DSP front-end + speaker model + statistical evaluation.
%
%   USAGE
%     VoiceSecureSystem                             start the GUI
%     VoiceSecureSystem('collect', 'alice')         record one person for the dataset
%     R = VoiceSecureSystem('evaluate', 'dataset')  statistical evaluation (>= 20 people)
%
%   IDEA  (text-independent speaker verification)
%     Access depends on WHO is speaking, never on WHAT is said.
%       Enroll  : 3 DIFFERENT sentences -> MFCC frames of the voice (the model)
%       Verify  : ANY speech -> for every test frame find the closest enrolled
%                 frame (Euclidean distance) and average -> distance d
%                 accept  <=>  d < tau        (otherwise reject)
%     An impostor repeating the authorised user's exact words is rejected,
%     the authorised user is accepted whatever he or she says.
%
%   SIGNAL PATH  (every number below is one slide step of the presentation)
%     1  DC removal            x1[n] = x[n] - mean(x)
%     2  Moving average        x2 = x1 * h,  h[n] = 1/L                  [Exp 2]
%     3  Pre-emphasis          x3[n] = x2[n] - a*x2[n-1]                 [Exp 2, 5]
%     4  Framing + VAD         20 ms frames, 10 ms hop, energy gate
%     5  Hamming + FFT         P[k] = |FFT{frame}|^2, zero padded        [Exp 7, 8, 9]
%     6  Mel filterbank        26 triangular filters, 80 Hz - 4 kHz
%     7  Log + DCT             13-D MFCC c1..c13
%     8  Pitch / gender        autocorrelation (primary), PSD + HPS      [Exp 4, 7, 8]
%     9  Speaker model         pooled enrolment frames (<= 800)
%    10  Matching              mean nearest-frame Euclidean distance
%    11  Decision              accept <=> distance < tau
%
%   SYLLABUS MAP  (tags like [Exp 8] are repeated next to the code)
%     Exp 1,2  signal operations, linear convolution  -> moving-average filter,
%                                                         pre-emphasis (conv)
%     Exp 3    sampling, Nyquist                       -> fs = 16 kHz, band limit
%     Exp 4    autocorrelation, normalised correlation,
%              WGN and SNR, periodicity in noise       -> pitch (F0), noise test
%     Exp 5,6  Z-transform, pole-zero plot, stability  -> filter analysis figure
%     Exp 7    power spectrum, DTFT                    -> PSD, filter response
%     Exp 8    DFT / FFT, zero padding, circular vs linear -> every spectrum
%     Exp 9    window functions (Hamming, Bartlett)    -> frame windowing, Mel filters
%
%   NOT IN THE SYLLABUS (explained in the report): Mel filterbank + log + DCT (MFCC),
%   energy-based voice-activity detection, nearest-neighbour frame matching,
%   FAR / FRR / EER statistics, MATLAB uifigure GUI.
%
%   FILE LAYOUT
%     1  Entry point            configuration and command-line modes
%     2  GUI layout             figure, inputs, buttons, banner, plots
%     3  GUI callbacks          enroll, verify, gender, play, evaluate, clear
%     4  GUI helpers            (nested) name check, recording, plotting, status
%     5  Configuration          every tunable parameter in one place
%     6  DSP front-end          signal -> MFCC frames
%     7  Pitch and gender       autocorrelation, HPS, long-term PSD
%     8  Speaker model          training, matching, decision, threshold
%     9  Model storage          load / save the voice models
%    10  Data collection        command-line recording of the dataset
%    11  Evaluation engine      scores, FAR / FRR / EER, noise, filter length
%    12  Evaluation plots       figures of the statistical evaluation
%    13  Generic helpers        option parsing, small GUI utilities
%
%   DATA  (next to this file)
%     voice_models.mat                  enrolled speaker models
%     dataset/<speaker>/enroll_*.wav    different sentences (build the model)
%     dataset/<speaker>/test_*.wav      the SAME phrase for every speaker
%
%   REQUIREMENTS
%     MATLAB R2019b or newer and a microphone. No toolbox is required:
%     window, DCT, autocorrelation, noise generation are all written below.
%
%   LIMITATIONS: educational prototype. There is no liveness / anti-spoofing
%   check (a replayed recording is accepted) and the voice data are stored
%   unencrypted.

%% ========================================================================
%  PART 1 : ENTRY POINT   configuration and command-line modes (no GUI)
%% ========================================================================
R   = [];
cfg = defaultConfig();

if nargin > 0
    switch lower(mode)
        case 'collect'
            collectData(cfg, varargin{:});
        case 'evaluate'
            R = evaluateDataset(cfg, varargin{:});
        otherwise
            error('VoiceSecureSystem:mode', 'Unknown mode "%s" (use ''collect'' or ''evaluate'').', mode);
    end
    return;
end
if ~isfolder(cfg.dataDir), mkdir(cfg.dataDir); end

%% ========================================================================
%  PART 2 : GUI LAYOUT
%% ========================================================================
% Size the window from the screen so nothing is clipped on small / scaled displays.
screenSz = get(0, 'ScreenSize');
figW = min(1150, screenSz(3) - 80);
figH = min(780,  screenSz(4) - 140);
fig = uifigure('Name', 'Voice-Based Secure Access System', ...
    'Position', [max(20, (screenSz(3) - figW)/2), max(40, (screenSz(4) - figH)/2), figW, figH], ...
    'Color', [0.96 0.96 0.98]);

rootGrid = uigridlayout(fig, [6 1]);
rootGrid.RowHeight  = {36, 40, 44, 52, '1x', 24};
rootGrid.Padding    = [12 10 12 8];
rootGrid.RowSpacing = 8;

% ---- row 1: title ----
titleLabel = uilabel(rootGrid, 'Text', 'Voice-Based Secure Access System', ...
    'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
titleLabel.Layout.Row = 1;

% ---- row 2: user name + threshold ----
inputGrid = uigridlayout(rootGrid, [1 8]);
inputGrid.Layout.Row     = 2;
inputGrid.Padding        = [0 0 0 0];
inputGrid.ColumnSpacing  = 10;
inputGrid.ColumnWidth    = {80, 220, 40, 100, 34, '1x', 34, 56};

nameLabel = uilabel(inputGrid, 'Text', 'User name:', 'HorizontalAlignment', 'right');
nameLabel.Layout.Column = 1;
nameEdit = uieditfield(inputGrid, 'text', ...
    'Tooltip', 'Letters, digits, "_" or "-" (max 32). Leave empty on Verify for open-set identification.');
nameEdit.Layout.Column = 2;

thrLabel = uilabel(inputGrid, 'Text', 'Max distance:', 'HorizontalAlignment', 'right');
thrLabel.Layout.Column = 4;
thrLoLabel = uilabel(inputGrid, 'Text', num2str(cfg.thrLimits(1)), ...
    'HorizontalAlignment', 'right', 'FontColor', [0.40 0.40 0.45]);
thrLoLabel.Layout.Column = 5;
thrSlider = uislider(inputGrid, 'Limits', cfg.thrLimits, 'Value', cfg.tau, ...
    'MajorTicks', [], 'MinorTicks', [], ...
    'ValueChangingFcn', @onThresholdChange, 'ValueChangedFcn', @onThresholdChange);
thrSlider.Layout.Column = 6;
thrHiLabel = uilabel(inputGrid, 'Text', num2str(cfg.thrLimits(2)), ...
    'HorizontalAlignment', 'left', 'FontColor', [0.40 0.40 0.45]);
thrHiLabel.Layout.Column = 7;
thrValue = uilabel(inputGrid, 'Text', sprintf('%.2f', cfg.tau), ...
    'FontWeight', 'bold', 'HorizontalAlignment', 'center');
thrValue.Layout.Column = 8;

% ---- row 3: buttons ----
btnGrid = uigridlayout(rootGrid, [1 6]);
btnGrid.Layout.Row = 3;
btnGrid.Padding    = [0 0 0 0];
buttons = [ ...
    makeButton(btnGrid, 1, sprintf('Enroll (%d x %d s)', cfg.enrollTakes, cfg.enrollSec), ...
        [0.72 0.90 0.72], @(~,~) safeRun(@enrollAction)), ...
    makeButton(btnGrid, 2, sprintf('Verify (%d s)', cfg.testSec), ...
        [0.72 0.82 0.96], @(~,~) safeRun(@verifyAction)), ...
    makeButton(btnGrid, 3, 'Detect Gender', ...
        [0.97 0.88 0.66], @(~,~) safeRun(@genderAction)), ...
    makeButton(btnGrid, 4, 'Statistical Evaluation', ...
        [0.96 0.74 0.80], @(~,~) safeRun(@evalAction)), ...
    makeButton(btnGrid, 5, 'Play Voice', ...
        [0.78 0.88 0.96], @(~,~) safeRun(@playAction)), ...
    makeButton(btnGrid, 6, 'Clear Database', ...
        [0.86 0.86 0.86], @(~,~) safeRun(@clearAction)) ];

% ---- row 4: access result banner ----
resultLabel = uilabel(rootGrid, 'Text', '', 'FontSize', 14, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'WordWrap', 'on');
resultLabel.Layout.Row = 4;

% ---- row 5: plots ----
plotGrid = uigridlayout(rootGrid, [2 2]);
plotGrid.Layout.Row = 5;
plotGrid.Padding    = [0 0 0 0];
ax1 = makeAxes(plotGrid, 1, 1, 'Waveform (time domain)',           'Time (s)',       'Amplitude');
ax2 = makeAxes(plotGrid, 1, 2, 'Long-term PSD (pitch / gender)',   'Frequency (Hz)', 'PSD (dB/Hz)');
ax3 = makeAxes(plotGrid, 2, 1, 'MFCC frames: test vs enrolled',    'MFCC c1',        'MFCC c2');
ax4 = makeAxes(plotGrid, 2, 2, 'Matching score (distance)',        'Enrolled user',  'Mean Euclidean distance');

% ---- row 6: status bar ----
statusLabel = uilabel(rootGrid, 'Text', 'Ready', 'FontColor', [0.35 0.35 0.40]);
statusLabel.Layout.Row = 6;

showResult('info', 'Enroll a user (3 different sentences), then press Verify and say ANY sentence.');

%% ========================================================================
%  PART 3 : GUI CALLBACKS   (nested functions, share the GUI handles)
%% ========================================================================

    function onThresholdChange(~, evt)
        thrValue.Text = sprintf('%.2f', evt.Value);
    end

    function safeRun(action)
        % Runs a callback with buttons disabled and a uniform error handler.
        setBusy(true);
        cleaner = onCleanup(@() setBusy(false)); %#ok<NASGU>
        try
            action();
        catch ME
            if isvalid(fig)
                uialert(fig, ME.message, 'Unexpected error');
            end
        end
    end

    % ---------------------------------------------------------------- Enroll
    function enrollAction()
        [name, valid] = readUserName(true);
        if ~valid, return; end

        models = loadModels(cfg);
        idx    = findUser(models, name);
        if ~isempty(idx)
            choice = uiconfirm(fig, sprintf('User "%s" already exists. Overwrite?', name), ...
                'Confirm overwrite', 'Options', {'Overwrite', 'Cancel'}, ...
                'DefaultOption', 2, 'CancelOption', 2);
            if strcmp(choice, 'Cancel'), return; end
        end

        % Different sentences each time: the model must describe the VOICE,
        % not a particular phrase (this is what makes it text-independent).
        nTakes = min(cfg.enrollTakes, numel(cfg.enrollPrompts));
        takes  = cell(1, nTakes);
        feats  = cell(1, nTakes);
        f0s    = nan(1, nTakes);
        for k = 1:nTakes
            showResult('info', sprintf('Take %d/%d - read aloud:  "%s"', k, nTakes, cfg.enrollPrompts{k}));
            [y, ok] = captureVoice(sprintf('Enrollment %d/%d', k, nTakes), cfg.enrollSec);
            if ~ok, return; end
            F = extractFeatures(y, cfg, struct('pitch', true, 'psd', true));
            if ~F.ok
                uialert(fig, F.message, 'Enrollment aborted');
                return;
            end
            takes{k} = y;
            feats{k} = F.mfcc;
            f0s(k)   = F.f0;
            plotAnalysis(F, sprintf('%s (take %d/%d)', name, k, nTakes), []);
        end

        model = trainModel(feats, cfg, name);
        model.f0 = median(f0s, 'omitnan');
        model.gender = genderFromF0(model.f0, cfg);

        if isempty(models),  models = model;
        elseif isempty(idx), models(end+1) = model;
        else,                models(idx) = model;
        end
        saveModels(cfg, models);

        % keep the raw takes in the evaluation-dataset layout <dataDir>/<name>/enroll_k.wav
        folder = fullfile(cfg.dataDir, name);
        if ~isfolder(folder), mkdir(folder); end
        old = dir(fullfile(folder, 'enroll*.wav'));
        for k = 1:numel(old), delete(fullfile(old(k).folder, old(k).name)); end
        for k = 1:nTakes
            audiowrite(fullfile(folder, sprintf('enroll_%d.wav', k)), takes{k}, cfg.fs);
        end

        % Threshold optimisation on the enrolment takes (needs >= 2 users).
        thrNote = '';
        tauSuggest = suggestThreshold(models, cfg);
        if isfinite(tauSuggest)
            lim = thrSlider.Limits;
            thrSlider.Value = min(max(tauSuggest, lim(1)), lim(2));
            thrValue.Text   = sprintf('%.2f', thrSlider.Value);
            thrNote = sprintf('\nThreshold auto-set to %.2f (EER on enrolment takes, %d users).', ...
                thrSlider.Value, numel(models));
        end

        showResult('info', sprintf('User "%s" enrolled (%d takes, %d speech frames).', ...
            name, nTakes, model.nFrames));
        uialert(fig, sprintf(['User "%s" enrolled.\nGender: %s (F0 = %.0f Hz)\n' ...
            'Speech frames: %d | stored reference frames: %d%s'], name, model.gender, model.f0, ...
            model.nFrames, size(model.ref, 1), thrNote), 'Enrollment complete', 'Icon', 'success');
    end

    % ---------------------------------------------------------------- Verify
    function verifyAction()
        [claimed, valid] = readUserName(false);
        if ~valid, return; end

        models = loadModels(cfg);
        if isempty(models)
            uialert(fig, 'No users are enrolled yet.', 'Empty database');
            return;
        end
        if any([models.maLen] ~= cfg.maLen)
            uialert(fig, sprintf(['Users were enrolled with a different filter length (%d vs %d). ' ...
                'Use Clear Database and enroll again.'], models(1).maLen, cfg.maLen), 'Configuration changed');
            return;
        end
        names    = {models.name};
        claimIdx = [];
        if ~isempty(claimed)
            claimIdx = findUser(models, claimed);
            if isempty(claimIdx)
                uialert(fig, sprintf('User "%s" is not enrolled.', claimed), 'Unknown user');
                return;
            end
        end

        cfgNow     = cfg;
        cfgNow.tau = thrSlider.Value;

        showResult('info', 'Speak ANY sentence - the system checks WHO you are, not WHAT you say.');
        [y, ok] = captureVoice('Verification', cfg.testSec);
        if ~ok, return; end
        F = extractFeatures(y, cfgNow, struct('pitch', true, 'psd', true));
        if ~F.ok
            uialert(fig, F.message, 'Verification failed');
            return;
        end

        % ---- the decision (the ONLY place where access is granted) ----
        out = decideAccess(F.mfcc, models, cfgNow, claimIdx);

        % ---- plots ----
        plotAnalysis(F, 'test voice', models(out.who));
        resetAxes(ax4);
        bar(ax4, 1:numel(out.allDist), out.allDist);
        yline(ax4, cfgNow.tau, '--r', 'Threshold', 'LineWidth', 1.2);
        ax4.XTick = 1:numel(names);
        ax4.XTickLabel = names;
        ax4.XTickLabelRotation = 30;
        ax4.TickLabelInterpreter = 'none';
        decorate(ax4, 'Matching score (distance to each enrolled user)', ...
            'Enrolled user', 'Mean Euclidean distance');

        % ---- verdict ----
        if out.accept
            showResult('granted', sprintf( ...
                'ACCESS GRANTED - %s (distance %.2f < %.2f)  |  Secret: "%s"', ...
                models(out.who).name, out.dist, cfgNow.tau, cfg.secret));
        else
            [~, best] = min(out.allDist);
            showResult('denied', sprintf( ...
                'ACCESS DENIED - distance %.2f >= %.2f (closest user: %s)', ...
                out.dist, cfgNow.tau, models(best).name));
        end
    end

    % ---------------------------------------------------------------- Gender
    function genderAction()
        showResult('info', 'Speak normally for the gender / pitch analysis.');
        [y, ok] = captureVoice('Gender detection', cfg.testSec);
        if ~ok, return; end
        F = extractFeatures(y, cfg, struct('pitch', true, 'psd', true));
        if ~F.ok
            uialert(fig, F.message, 'Gender detection failed');
            return;
        end
        plotAnalysis(F, 'gender test', []);
        if isfinite(F.f0)
            msg = sprintf(['Detected gender: %s\nPitch F0 (autocorrelation): %.0f Hz\n' ...
                'PSD-based F0 (harmonic product spectrum): %.0f Hz'], F.gender, F.f0, F.f0psd);
        else
            msg = 'No voiced speech found - gender could not be determined.';
        end
        showResult('info', strrep(msg, newline, '   |   '));
        uialert(fig, msg, 'Gender detection', 'Icon', 'info');
    end

    % ------------------------------------------------------------------ Play
    function playAction()
        [name, valid] = readUserName(true);
        if ~valid, return; end
        files = dir(fullfile(cfg.dataDir, name, 'enroll*.wav'));
        if isempty(files)
            uialert(fig, sprintf('No recording found for "%s".', name), 'Not found');
            return;
        end
        y = [];
        for k = 1:numel(files)
            [yk, fsk] = audioread(fullfile(files(k).folder, files(k).name));
            y = [y; yk(:, 1)]; %#ok<AGROW>
        end
        sound(y, fsk);
    end

    % -------------------------------------------------------------- Evaluate
    function evalAction()
        folder = uigetdir(cfg.dataDir, 'Select dataset folder (one sub-folder per speaker)');
        if isequal(folder, 0), return; end

        cfgNow     = cfg;
        cfgNow.tau = thrSlider.Value;
        progress = uiprogressdlg(fig, 'Title', 'Statistical evaluation', ...
            'Message', 'Running all experiments (this can take a few minutes)...', 'Indeterminate', 'on');
        try
            res = evaluateDataset(cfgNow, folder);
        catch ME
            closeIfValid(progress);
            uialert(fig, ME.message, 'Evaluation failed');
            return;
        end
        closeIfValid(progress);

        figure(fig);
        choice = uiconfirm(fig, sprintf( ...
            'Equal Error Rate = %.1f%% at distance threshold %.2f.\nApply this threshold?', ...
            100*res.eer, res.tauEER), 'Threshold suggestion', ...
            'Options', {'Apply', 'Keep current'}, 'DefaultOption', 1, 'CancelOption', 2);
        if strcmp(choice, 'Apply')
            lim = thrSlider.Limits;
            thrSlider.Value = min(max(res.tauEER, lim(1)), lim(2));
            thrValue.Text   = sprintf('%.2f', thrSlider.Value);
        end
    end

    % ----------------------------------------------------------------- Clear
    function clearAction()
        choice = uiconfirm(fig, ['Delete all enrolled voice models?' newline ...
            '(The recordings in the dataset folder are kept.)'], ...
            'Confirm', 'Options', {'Delete', 'Cancel'}, 'DefaultOption', 2, 'CancelOption', 2);
        if strcmp(choice, 'Cancel'), return; end
        saveModels(cfg, []);
        resetAxes(ax1); resetAxes(ax2); resetAxes(ax3); resetAxes(ax4);
        showResult('info', 'Models cleared.');
    end

%% ========================================================================
%  PART 4 : GUI HELPERS   (nested functions, share the GUI handles)
%% ========================================================================

    function [name, valid] = readUserName(required)
        name = strtrim(nameEdit.Value);
        if isempty(name)
            valid = ~required;
        else
            valid = ~isempty(regexp(name, '^[A-Za-z0-9_-]{1,32}$', 'once'));
        end
        if ~valid
            uialert(fig, ['Enter a user name of 1-32 characters ' ...
                '(letters, digits, "_" or "-").'], 'Invalid user name');
        end
    end

    function [y, ok] = captureVoice(prompt, seconds)
        y = []; ok = false;
        try
            rec = audiorecorder(cfg.fs, 16, 1);
            setStatus([prompt ': get ready...']);
            pause(0.6);
            setStatus([prompt ': RECORDING - speak now']);
            recordblocking(rec, seconds);
            y  = getaudiodata(rec);
            ok = true;
        catch ME
            uialert(fig, sprintf('Recording failed: %s', ME.message), 'Microphone error');
        end
        setStatus('Processing...');
    end

    function plotAnalysis(F, label, model)
        % (1) waveform: DC-free signal (gray) and after the moving-average filter (blue)
        t = (0:numel(F.dc)-1) / cfg.fs;
        resetAxes(ax1);
        plot(ax1, t, F.dc, 'Color', [0.65 0.65 0.65]);  hold(ax1, 'on');
        plot(ax1, t, F.den, 'b');                       hold(ax1, 'off');
        xlim(ax1, [0 t(end)]);
        decorate(ax1, ['Waveform (gray) / after MA filter (blue) - ' label], 'Time (s)', 'Amplitude');

        % (2) long-term PSD with the estimated F0
        resetAxes(ax2);
        if ~isempty(F.psdF)
            plot(ax2, F.psdF, F.psdP, 'LineWidth', 1.2);
            xlim(ax2, [0 1000]);
            if isfinite(F.f0)
                xline(ax2, F.f0, '--r', sprintf('F0 = %.0f Hz', F.f0));
            end
        end
        decorate(ax2, ['Long-term PSD - ' F.gender], 'Frequency (Hz)', 'PSD (dB/Hz)');

        % (3) MFCC frames c1 vs c2: this recording against the enrolled model
        resetAxes(ax3);
        if ~isempty(model)
            scatter(ax3, model.ref(:, 1), model.ref(:, 2), 6, [0.85 0.30 0.30], 'filled', ...
                'MarkerFaceAlpha', 0.25, 'DisplayName', ['Enrolled frames: ' model.name]);
            hold(ax3, 'on');
        end
        scatter(ax3, F.mfcc(:, 1), F.mfcc(:, 2), 8, [0.15 0.35 0.80], 'filled', ...
            'MarkerFaceAlpha', 0.5, 'DisplayName', 'This recording');
        hold(ax3, 'off');
        lg = legend(ax3, 'Location', 'best');
        lg.Interpreter = 'none';
        decorate(ax3, 'MFCC frames (c1 vs c2)', 'MFCC c1', 'MFCC c2');
    end

    function showResult(kind, msg)
        switch kind
            case 'granted', bg = [0.80 0.93 0.80]; fg = [0.00 0.40 0.00];
            case 'denied',  bg = [0.98 0.83 0.83]; fg = [0.60 0.00 0.00];
            otherwise,      bg = [0.90 0.90 0.93]; fg = [0.20 0.20 0.25];
        end
        resultLabel.Text            = msg;
        resultLabel.BackgroundColor = bg;
        resultLabel.FontColor       = fg;
    end

    function setStatus(msg)
        if isvalid(fig)
            statusLabel.Text = msg;
            drawnow;
        end
    end

    function setBusy(tf)
        if ~isvalid(fig), return; end
        state = 'on';
        if tf, state = 'off'; end
        set(buttons, 'Enable', state);
        if ~tf, statusLabel.Text = 'Ready'; end
        drawnow;
    end
end

%% ========================================================================
%  PART 5 : CONFIGURATION   (every tunable parameter lives here)
%% ========================================================================

function cfg = defaultConfig()
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
cfg.dataDir   = fullfile(here, 'dataset');          % <dataDir>/<speaker>/enroll_*.wav, test_*.wav
cfg.modelFile = fullfile(here, 'voice_models.mat');

% ---- acquisition  [Exp 3: sampling theorem]
cfg.fs           = 16000;   % sampling rate (Hz). Nyquist = 8 kHz, enough for speech
cfg.enrollSec    = 6;       % one enrolment take (s)
cfg.testSec      = 4;       % one verification / test recording (s)
cfg.enrollTakes  = 3;       % different sentences per user
cfg.minPeak      = 1e-3;    % below this the recording is treated as silence
cfg.minSpeechSec = 1.0;     % minimum amount of detected speech (s)

% ---- front-end (20 ms frames, 10 ms hop = 10 ms overlap, Hamming window)
cfg.maLen      = 3;         % moving-average length L (1 = off)      [Exp 2: convolution]
cfg.preEmph    = 0.97;      % pre-emphasis y[n] = x[n] - a*x[n-1]    [Exp 2]
cfg.frameMs    = 20;
cfg.hopMs      = 10;
cfg.nfft       = 512;       % FFT length > frame length => zero padding   [Exp 8]
cfg.numFilters = 26;        % triangular Mel filters (extra topic: MFCC)
cfg.numCeps    = 13;        % 13-D MFCC vector (c1..c13; c0 is discarded)
cfg.fLow       = 80;        % Mel filterbank lower edge (Hz)
cfg.fHigh      = 4000;      % Mel filterbank upper edge (Hz)
cfg.floorDb    = 30;        % per-frame log-spectral floor (dB below the frame peak)
cfg.vadDb      = 25;        % keep frames within this many dB of the loudest frame

% ---- pitch / gender  [Exp 4, Exp 7]
cfg.f0Range       = [70 300];
cfg.voicingThr    = 0.30;   % normalised autocorrelation peak needed for "voiced"
cfg.genderSplitHz = 165;    % F0 < 165 Hz -> Male, otherwise Female

% ---- speaker model and decision
cfg.method       = 'frames';  % 'frames' (text-independent) | 'mean' (mean-MFCC baseline)
cfg.maxRefFrames = 800;       % at most this many enrolment frames are stored per user
cfg.tau          = 2.0;       % accept if distance < tau  (calibrate: auto / evaluation)
cfg.thrLimits    = [0.5 15];  % range of the GUI threshold slider

% ---- prompts (enrolment needs DIFFERENT, phonetically varied sentences)
cfg.enrollPrompts = { ...
    'The quick brown fox jumps over the lazy dog, and the river runs past the old stone bridge.', ...
    'Please count from twenty one to forty, and then say the days of the week slowly.', ...
    'She sells sea shells by the sea shore, while the sun sets behind the quiet green hills.', ...
    'Pack my box with five dozen liquor jugs, and bring them to the garage before midnight.'};
cfg.testPhrase = 'Open the door, this is my voice, please let me in.';
cfg.secret     = 'The eagle flies at midnight';

assert(cfg.enrollTakes >= 2, 'cfg.enrollTakes must be >= 2.');
end

%% ========================================================================
%  PART 6 : DSP FRONT-END   signal -> 13-D MFCC frames (+ energy, pitch, PSD)
%% ========================================================================

function F = extractFeatures(y, cfg, opts)
%EXTRACTFEATURES  Pre-processing + frame-based feature extraction.
%   opts.pitch / opts.psd (optional): also compute F0 / gender / long-term PSD.
%
%   Step by step
%     1. DC removal                    x1[n] = x[n] - mean(x)
%     2. Moving-average filter         x2 = x1 * h,  h[n] = 1/L, n = 0..L-1   [Exp 2]
%     3. Pre-emphasis                  x3[n] = x2[n] - a*x2[n-1]              [Exp 2]
%     4. Framing                       20 ms frames, 10 ms hop
%     5. Energy + VAD                  keep frames within vadDb of the loudest
%     6. Hamming window                w[n] = 0.54 - 0.46 cos(2 pi n/(N-1))   [Exp 9]
%     7. Power spectrum                P[k] = |FFT{frame}|^2, zero padded     [Exp 7, 8]
%     8. Mel filterbank -> log -> DCT  MFCC c1..c13                           [extra]
if nargin < 3, opts = struct(); end
y = y(:);
F = struct('ok', false, 'message', '', 'dc', [], 'den', [], 'logE', [], 'keep', [], ...
    'mfcc', zeros(0, cfg.numCeps), 'nFrames', 0, 'f0', NaN, 'f0psd', NaN, ...
    'gender', 'Unknown', 'psdF', [], 'psdP', []);

if isempty(y) || max(abs(y)) < cfg.minPeak
    F.message = 'No signal detected. Check the microphone and its input level.';
    return;
end

% 1) DC offset removal
y    = y - mean(y);
F.dc = y;

% 2) moving-average denoising: linear convolution with a rectangular pulse [Exp 2].
%    For white noise the noise power drops by 1/L; the price is a low-pass
%    effect on the speech (first spectral null at fs/L) -> trade-off, see evaluation.
if cfg.maLen > 1
    h = ones(cfg.maLen, 1) / cfg.maLen;
    y = causalConv(y, h);
end
F.den = y;

% 3) pre-emphasis: 2-tap FIR high-pass, H(z) = 1 - a z^-1 (zero at z = a)  [Exp 2, 5]
yp = causalConv(y, [1; -cfg.preEmph]);

% 4) framing
flen = round(cfg.frameMs * 1e-3 * cfg.fs);
hop  = round(cfg.hopMs   * 1e-3 * cfg.fs);
frP  = frameSignal(yp, flen, hop);        % pre-emphasised frames -> spectrum
frE  = frameSignal(y,  flen, hop);        % plain frames          -> energy, PSD
if isempty(frP)
    F.message = 'Recording is shorter than one analysis frame.';
    return;
end

% 5) frame energy and voice-activity detection (silent frames are discarded)
E      = sum(frE.^2, 1);
F.logE = 10 * log10(E + eps);
F.keep = E > max(E) * 10^(-cfg.vadDb / 10);
frP    = frP(:, F.keep);
frE    = frE(:, F.keep);

% 6)-7) Hamming window and power spectrum (zero padded to nfft)
frP = frP .* hammingWin(flen);
P   = abs(fft(frP, cfg.nfft, 1)).^2;
P   = P(1:cfg.nfft/2 + 1, :);

% 8) Mel filterbank -> log -> DCT
M = melFilterbank(cfg) * P;                            % numFilters x nFrames
M = max(M, max(M, [], 1) * 10^(-cfg.floorDb / 10));   % log-spectral floor (noise robustness)
C = dctMatrix(cfg.numFilters, cfg.numCeps + 1) * log(M + 1e-10);
F.mfcc    = C(2:end, :)';                              % c1..c13, one row per speech frame
F.nFrames = size(F.mfcc, 1);

minFrames = ceil(cfg.minSpeechSec / (cfg.hopMs * 1e-3));
if F.nFrames < minFrames
    F.message = sprintf(['Not enough speech detected (%.1f s needed). ' ...
        'Speak closer to the microphone.'], cfg.minSpeechSec);
    return;
end
F.ok = true;

% optional: pitch (autocorrelation, primary) and PSD (secondary) -> gender
if isfield(opts, 'pitch') && opts.pitch
    [F.f0, F.gender] = estimatePitch(y, cfg);
end
if isfield(opts, 'psd') && opts.psd
    [F.psdF, F.psdP] = longTermPSD(frE, cfg);
    F.f0psd = psdPitchHPS(reshape(frE(:, 1:2:end), [], 1), cfg);  % speech-only, non-overlapping frames
end
if ~isfinite(F.f0) && isfinite(F.f0psd)          % fallback when autocorrelation finds no voiced frame
    F.f0     = F.f0psd;
    F.gender = genderFromF0(F.f0, cfg);
end
end

function y = causalConv(x, h)
%CAUSALCONV  Linear convolution [Exp 2], trimmed to the input length (causal filtering).
y = conv(x(:), h(:));
y = y(1:numel(x));
end

function frames = frameSignal(y, flen, hop)
%FRAMESIGNAL  Overlapping frames of a column vector, one frame per column.
nf = floor((numel(y) - flen) / hop) + 1;
if nf < 1
    frames = zeros(flen, 0);
    return;
end
frames = y((1:flen)' + (0:nf-1) * hop);
end

function w = hammingWin(N)
%HAMMINGWIN  Hamming window [Exp 9]: main lobe 8*pi/N wide, first side lobe about -43 dB.
w = 0.54 - 0.46 * cos(2*pi*(0:N-1)' / (N-1));
end

function fb = melFilterbank(cfg)
%MELFILTERBANK  Triangular filters spaced on the Mel scale. [extra topic]
%   Mel scale: m = 2595*log10(1 + f/700) (ear resolves low frequencies finely).
%   Each triangle has the shape of a Bartlett window [Exp 9].
nBins  = cfg.nfft/2 + 1;
hz2mel = @(f) 2595 * log10(1 + f/700);
mel2hz = @(m) 700 * (10.^(m/2595) - 1);
edges  = mel2hz(linspace(hz2mel(cfg.fLow), hz2mel(cfg.fHigh), cfg.numFilters + 2));
binHz  = (0:nBins-1) * cfg.fs / cfg.nfft;
fb = zeros(cfg.numFilters, nBins);
for m = 1:cfg.numFilters
    lo = edges(m); ctr = edges(m+1); hi = edges(m+2);
    fb(m, :) = max(0, min((binHz - lo) / (ctr - lo), (hi - binHz) / (hi - ctr)));
end
end

function D = dctMatrix(M, K)
%DCTMATRIX  First K rows of the orthonormal DCT-II matrix for a length-M input. [extra topic]
%   c[k] = sqrt(2/M) * sum_n x[n] cos(pi*k*(2n+1)/(2M));  c0 scaled by 1/sqrt(2).
%   The DCT is a real-valued cousin of the DFT [Exp 8]; it decorrelates the log-Mel energies.
n = 0:M-1;
k = (0:K-1)';
D = sqrt(2/M) * cos(pi * k .* (2*n + 1) / (2*M));
D(1, :) = D(1, :) / sqrt(2);
end

%% ========================================================================
%  PART 7 : PITCH, PSD AND GENDER   [Exp 4 correlation, Exp 7 PSD, Exp 8 FFT]
%% ========================================================================

function [f0, gender] = estimatePitch(y, cfg)
%ESTIMATEPITCH  Median F0 of voiced frames from the NORMALISED AUTOCORRELATION.  [Exp 4]
%   Voiced speech is periodic, so its autocorrelation has a peak at the pitch
%   period T0; F0 = fs/T0. The 40 ms frame holds at least 2 periods for F0 >= 70 Hz.
fs   = cfg.fs;
flen = round(0.040 * fs);
hop  = round(cfg.hopMs * 1e-3 * fs);
f0 = NaN; gender = 'Unknown';

fr = frameSignal(y, flen, hop);
if isempty(fr), return; end
E  = sum(fr.^2, 1);
fr = fr(:, E > max(E) * 10^(-cfg.vadDb / 10));
if isempty(fr), return; end
fr = fr - mean(fr, 1);

% Autocorrelation through the FFT (Wiener-Khinchin: ACF = IFFT{|FFT|^2}).
% Zero padding to 2*flen turns the CIRCULAR correlation into the LINEAR one [Exp 8].
r = real(ifft(abs(fft(fr, 2*flen, 1)).^2, [], 1));
lagMin  = floor(fs / cfg.f0Range(2));
lagMax  = ceil(fs / cfg.f0Range(1));
numLags = lagMax - lagMin + 1;
r = r(1:lagMax+1, :) ./ max(r(1, :), eps);            % normalise: r[0] = 1  [Exp 4]

[pk, ix] = max(r(lagMin+1:lagMax+1, :), [], 1);        % strongest peak in the pitch range
voiced   = pk > cfg.voicingThr & ix > 1 & ix < numLags;
if ~any(voiced), return; end

f0     = median(fs ./ (lagMin + ix(voiced) - 1));
gender = genderFromF0(f0, cfg);
end

function f0 = psdPitchHPS(y, cfg)
%PSDPITCHHPS  F0 from the PSD with the harmonic product spectrum.  [Exp 7, 8]
%   |FFT|^2 of a voiced sound is a comb of harmonics at F0, 2F0, 3F0 ...
%   A plain PSD peak often lands on the 2nd harmonic of a male voice (an octave
%   too high). Multiplying the PSD with its 2x and 3x compressed copies makes
%   all harmonics line up at F0 and removes that ambiguity.
f0 = NaN;
N  = numel(y);
if N < 2*cfg.fs/cfg.f0Range(1), return; end
Y  = fft(y .* hammingWin(N));
P  = abs(Y(1:floor(N/2) + 1)).^2;                    % power spectrum  [Exp 7]
f  = (0:floor(N/2))' * cfg.fs / N;
P  = conv(P, ones(5, 1) / 5, 'same');                % light smoothing (5-point moving average)
nH   = 3;
nMax = floor(numel(P) / nH);
hps  = P(1:nMax);
for h = 2:nH
    hps = hps .* P(1:h:h*nMax);                      % P at bins 1, 1+h, 1+2h ...
end
idx = find(f(1:nMax) >= cfg.f0Range(1) & f(1:nMax) <= cfg.f0Range(2));
if isempty(idx), return; end
[~, i] = max(hps(idx));
f0 = f(idx(i));
end

function [f, Pdb] = longTermPSD(frames, cfg)
%LONGTERMPSD  Welch-style averaged periodogram of the speech frames, one-sided. [Exp 7, 8]
f = []; Pdb = [];
if isempty(frames), return; end
nfft = 1024;
w    = hammingWin(size(frames, 1));
P    = mean(abs(fft(frames .* w, nfft, 1)).^2, 2) / (cfg.fs * sum(w.^2));
P    = P(1:nfft/2 + 1);
P(2:end-1) = 2 * P(2:end-1);
f    = (0:nfft/2)' * cfg.fs / nfft;
Pdb  = 10 * log10(P + 1e-12);
end

function gender = genderFromF0(f0, cfg)
if ~isfinite(f0)
    gender = 'Unknown';
elseif f0 < cfg.genderSplitHz
    gender = 'Male';
else
    gender = 'Female';
end
end

%% ========================================================================
%  PART 8 : SPEAKER MODEL, MATCHING AND DECISION
%% ========================================================================

% ---- training ------------------------------------------------------------

function model = trainModel(featList, cfg, name)
%TRAINMODEL  The voice model is the set of enrolment MFCC frames (at most cfg.maxRefFrames).
%   Frames of ALL enrolment sentences are pooled, so the model describes the
%   speaker's vocal-tract shapes over many sounds, not one particular phrase.
if ~iscell(featList), featList = {featList}; end
X = vertcat(featList{:});
model = struct('name', name, 'method', cfg.method, 'maLen', cfg.maLen, ...
    'ref', buildRef(X, cfg.maxRefFrames), 'takeFrames', {featList}, ...
    'mu', mean(X, 1), 'nFrames', size(X, 1), 'gender', 'Unknown', 'f0', NaN);
end

function ref = buildRef(X, maxFrames)
%BUILDREF  Uniform decimation to at most maxFrames frames (equal model size for every user).
step = max(1, ceil(size(X, 1) / maxFrames));
ref  = X(1:step:end, :);
end

% ---- matching ------------------------------------------------------------

function d = frameDistance(X, ref)
%FRAMEDISTANCE  Mean over test frames of the Euclidean distance to the closest reference frame.
d = mean(sqrt(min(sqDist(X, ref), [], 2)));
end

function D = sqDist(X, C)
%SQDIST  Squared Euclidean distance between all rows of X (n x d) and C (k x d):
%   |x - c|^2 = |x|^2 + |c|^2 - 2 x.c   (one matrix product instead of loops)
D = max(0, sum(X.^2, 2) + sum(C.^2, 2)' - 2 * (X * C'));
end

function d = scoreModels(X, models, cfg)
%SCOREMODELS  Distance between a test utterance (MFCC frames X) and each enrolled model.
d = inf(1, numel(models));
if isempty(X), return; end
for m = 1:numel(models)
    switch cfg.method
        case 'frames'
            d(m) = frameDistance(X, models(m).ref);
        case 'mean'                                  % baseline: ONE vector per speaker
            d(m) = norm(mean(X, 1) - models(m).mu);
        otherwise
            error('scoreModels:method', 'Unknown method "%s".', cfg.method);
    end
end
end

% ---- decision and threshold ---------------------------------------------

function out = decideAccess(X, models, cfg, claimed)
%DECIDEACCESS  Open-set decision. The ONLY place where access is granted.
%   claimed = []      : identification (closest enrolled user)
%   claimed = index   : verification of the claimed user
%   Rule: accept  <=>  distance < cfg.tau,  reject if distance >= tau.
if nargin < 4, claimed = []; end
d = scoreModels(X, models, cfg);
[dBest, iBest] = min(d);
if isempty(claimed)
    out.mode = 'identification';  out.who = iBest;   out.dist = dBest;
else
    out.mode = 'verification';    out.who = claimed; out.dist = d(claimed);
end
out.allDist = d;
out.tau     = cfg.tau;
out.accept  = isfinite(out.dist) && out.dist < cfg.tau;
end

function tau = suggestThreshold(models, cfg)
%SUGGESTTHRESHOLD  EER threshold from the enrolment takes of the enrolled users.
%   Genuine trial : one take against a model built from the OTHER takes of the same user.
%   Impostor trial: one take of another user against the full model (same sentence!).
%   The impostor says the very same words, so this is the hardest (same-phrase) case.
tau = NaN;
N = numel(models);
if N < 2 || ~strcmp(cfg.method, 'frames'), return; end
gen = []; imp = [];
for u = 1:N
    T = numel(models(u).takeFrames);
    if T < 2, return; end
    for t = 1:T
        others = models(u).takeFrames([1:t-1, t+1:T]);
        refLOO = buildRef(vertcat(others{:}), cfg.maxRefFrames);
        gen(end+1) = frameDistance(models(u).takeFrames{t}, refLOO);          %#ok<AGROW>
    end
    for v = [1:u-1, u+1:N]
        for t = 1:numel(models(v).takeFrames)
            imp(end+1) = frameDistance(models(v).takeFrames{t}, models(u).ref); %#ok<AGROW>
        end
    end
end
[~, tau] = errorCurves(gen(:), imp(:));
end

%% ========================================================================
%  PART 9 : MODEL STORAGE
%% ========================================================================

function models = loadModels(cfg)
models = [];
if isfile(cfg.modelFile)
    data   = load(cfg.modelFile, 'models');
    models = data.models;
end
end

function saveModels(cfg, models) %#ok<INUSD>
save(cfg.modelFile, 'models');
end

function idx = findUser(models, name)
if isempty(models), idx = []; return; end
idx = find(strcmpi({models.name}, name), 1);
end

%% ========================================================================
%  PART 10 : DATA COLLECTION   (command line:  VoiceSecureSystem('collect','alice'))
%% ========================================================================

function collectData(cfg, speakerName, nEnroll, nTest)
%COLLECTDATA  Record one speaker for the evaluation dataset.
%   enroll_k.wav : DIFFERENT sentences  (builds the model)
%   test_k.wav   : the SAME phrase for every speaker -> every impostor says
%                  exactly the words of the genuine user (same-phrase attack)
if nargin < 3, nEnroll = 3; end
if nargin < 4, nTest   = 5; end
if isempty(regexp(speakerName, '^[A-Za-z0-9_-]{1,32}$', 'once'))
    error('collectData:name', 'Use 1-32 characters: letters, digits, "_" or "-".');
end
folder = fullfile(cfg.dataDir, speakerName);
if ~isfolder(folder), mkdir(folder); end

for k = 1:nEnroll
    txt = cfg.enrollPrompts{mod(k-1, numel(cfg.enrollPrompts)) + 1};
    y = recordTake(sprintf('ENROLL %d/%d', k, nEnroll), txt, cfg.enrollSec, cfg);
    audiowrite(fullfile(folder, sprintf('enroll_%d.wav', k)), y, cfg.fs);
end
for k = 1:nTest
    y = recordTake(sprintf('TEST %d/%d (same phrase for every speaker)', k, nTest), ...
        cfg.testPhrase, cfg.testSec, cfg);
    audiowrite(fullfile(folder, sprintf('test_%d.wav', k)), y, cfg.fs);
end
fprintf('\nSaved to %s\n', folder);
end

function y = recordTake(label, text, seconds, cfg)
fprintf('\n[%s]\n  Read aloud: "%s"\n', label, text);
input('  Press ENTER to start recording... ', 's');
rec = audiorecorder(cfg.fs, 16, 1);
fprintf('  Recording %d s ...\n', seconds);
recordblocking(rec, seconds);
y = getaudiodata(rec);
end

%% ========================================================================
%  PART 11 : EVALUATION ENGINE
%% ========================================================================

function R = evaluateDataset(cfg, dataDir, opts)
%EVALUATEDATASET  Statistical evaluation (needs >= 2 speakers, >= 20 for the full curves).
%
%   Dataset layout (one folder per speaker):
%       dataset/<speaker>/enroll_*.wav   different sentences
%       dataset/<speaker>/test_*.wav     the SAME phrase for all speakers
%
%   Experiments
%     1. Accuracy / FAR / FRR vs threshold, EER, optimal tau
%     2. Confusion matrix (Accept/Reject x Genuine/Impostor) -> FAR and FRR
%     3. Open-set identification vs number of enrolled users (up to 20)
%     4. Accuracy vs noise level (WGN at a given SNR)           [Exp 4]
%     5. Accuracy vs moving-average length + filter analysis    [Exp 2, 5, 6, 7, 8]
%     6. Speaker-identification confusion matrix (N x N)
%     7. Text-independent frame matching vs mean-MFCC baseline
%   "Accuracy" = balanced accuracy = 100*(1 - (FAR+FRR)/2); at the EER
%   threshold this equals 100 - EER.
if nargin < 3 || isempty(opts), opts = struct(); end
if nargin < 2 || isempty(dataDir), dataDir = cfg.dataDir; end

snrList    = getopt(opts, 'snrList',    [-5 0 5 10 15 20 30 Inf]);
maList     = getopt(opts, 'maList',     [1 2 3 5 7 9 13]);
maDemo     = getopt(opts, 'maDemo',     max(3, cfg.maLen));
maSNR      = getopt(opts, 'maSNR',      [5 10 20 Inf]);
maxUsers   = getopt(opts, 'maxUsers',   20);
nSubsets   = getopt(opts, 'nSubsets',   10);
noisyEnrol = getopt(opts, 'noisyEnrol', false);   % true: noise also at enrolment (matched condition)
seed       = getopt(opts, 'seed',       1);
doPlot     = getopt(opts, 'plot',       true);

rngState = rng;                                   % keep the caller's random state
cleaner  = onCleanup(@() rng(rngState)); %#ok<NASGU>

if ~isfolder(dataDir)
    error('evaluateDataset:data', 'Dataset folder not found: %s', dataDir);
end
data = loadDataset(dataDir, cfg);
N    = numel(data);
if N < 2
    error('evaluateDataset:data', 'At least 2 speakers are required (found %d).', N);
end
fprintf('Speakers: %d | enrol files/speaker: %.1f | test files/speaker: %.1f\n', N, ...
    mean(arrayfun(@(s) numel(s.enroll), data)), mean(arrayfun(@(s) numel(s.test), data)));
cache = containers.Map('KeyType', 'char', 'ValueType', 'any');

%% 1) baseline: threshold sweep, EER, confusion matrix
fprintf('[1/5] Baseline scores ...\n');
[D0, lab]  = scoreMatrix(data, cfg, Inf, false, cache, seed);
[gen, imp] = trialScores(D0, lab, 1:N);
[eerVal, tauEER, tauAxis, FAR, FRR] = errorCurves(gen, imp);
tau    = getopt(opts, 'tau', tauEER);
balAcc = 100 * (1 - (FAR + FRR) / 2);

TA = sum(gen < tau);  FR = numel(gen) - TA;      % genuine : accepted / rejected
FA = sum(imp < tau);  TR = numel(imp) - FA;      % impostor: accepted / rejected
CM = [TA FR; FA TR];

[~, predIdx] = min(D0, [], 2);                   % closed-set identification (nearest model)
idCM  = accumarray([lab, predIdx], 1, [N N]);
idAcc = 100 * trace(idCM) / sum(idCM(:));

%% 2) open-set identification vs number of enrolled users
fprintf('[2/5] Accuracy vs number of users ...\n');
rng(seed);
nMax       = min(N, maxUsers);
userCounts = 2:nMax;
idRate     = nan(size(userCounts));
rejRate    = nan(size(userCounts));
for i = 1:numel(userCounts)
    n = userCounts(i);
    reps = nSubsets;
    if n == N, reps = 1; end
    a = zeros(1, reps);  b = nan(1, reps);
    for r = 1:reps
        S = sort(randperm(N, n));
        [a(r), b(r)] = openSetID(D0, lab, S, tau);
    end
    idRate(i)  = 100 * mean(a);
    rejRate(i) = 100 * mean(b, 'omitnan');
end

%% 3) frame matching vs mean-MFCC baseline
fprintf('[3/5] Model comparison ...\n');
methodNames = {'mean', 'frames'};
eerMethod   = zeros(1, 2);
for m = 1:2
    cm = cfg;  cm.method = methodNames{m};
    Dm = scoreMatrix(data, cm, Inf, false, cache, seed);
    [g, i] = trialScores(Dm, lab, 1:N);
    eerMethod(m) = 100 * errorCurves(g, i);
end

%% 4) accuracy vs SNR (no MA filter vs MA filter)
fprintf('[4/5] Accuracy vs SNR ...\n');
maVals = [1 maDemo];
balSNR = zeros(2, numel(snrList));
for a = 1:2
    ca = cfg;  ca.maLen = maVals(a);
    for s = 1:numel(snrList)
        Ds = scoreMatrix(data, ca, snrList(s), noisyEnrol, cache, seed);
        [g, i] = trialScores(Ds, lab, 1:N);
        balSNR(a, s) = 100 * (1 - (mean(i < tau) + mean(g >= tau)) / 2);
    end
end

%% 5) accuracy vs moving-average length
fprintf('[5/5] Moving-average trade-off ...\n');
accMA = zeros(numel(maSNR), numel(maList));
for s = 1:numel(maSNR)
    for l = 1:numel(maList)
        cl = cfg;  cl.maLen = maList(l);
        Dl = scoreMatrix(data, cl, maSNR(s), noisyEnrol, cache, seed);
        [g, i] = trialScores(Dl, lab, 1:N);
        accMA(s, l) = 100 * (1 - errorCurves(g, i));      % accuracy at the optimal threshold
    end
end

R = struct('numSpeakers', N, 'cfg', cfg, 'eer', eerVal, 'tauEER', tauEER, 'tau', tau, ...
    'tauAxis', tauAxis, 'FAR', FAR, 'FRR', FRR, 'balAcc', balAcc, 'CM', CM, ...
    'gen', gen, 'imp', imp, 'userCounts', userCounts, 'idRate', idRate, 'rejRate', rejRate, ...
    'methodNames', {methodNames}, 'eerMethod', eerMethod, ...
    'snrList', snrList, 'maVals', maVals, 'balSNR', balSNR, ...
    'maList', maList, 'maSNR', maSNR, 'accMA', accMA, 'idCM', idCM, 'idAcc', idAcc);
R.speakerNames = {data.name};

fprintf('\nEER = %.2f%% at tau = %.3f | at tau = %.3f: FAR = %.2f%%, FRR = %.2f%%\n', ...
    100*eerVal, tauEER, tau, 100*FA/(FA+TR), 100*FR/(FR+TA));
fprintf('EER  mean-MFCC baseline: %.2f%%   frame matching: %.2f%%\n', eerMethod(1), eerMethod(2));
fprintf('Closed-set identification accuracy (%d speakers): %.1f%%\n', N, idAcc);

if doPlot
    plotCore(R);
    plotRobustness(R);
    plotIdentification(R);
    plotFilterAnalysis(cfg, maList, maDemo);
end
end

% ---- dataset input and score matrix --------------------------------------

function data = loadDataset(dataDir, cfg)
d = dir(dataDir);
d = d([d.isdir] & ~startsWith({d.name}, '.'));
data = struct('name', {}, 'enroll', {}, 'test', {});
for k = 1:numel(d)
    folder = fullfile(dataDir, d(k).name);
    ef = dir(fullfile(folder, 'enroll*.wav'));
    tf = dir(fullfile(folder, 'test*.wav'));
    if isempty(ef) || isempty(tf)
        warning('evaluateDataset:skip', 'Skipping "%s" (needs enroll*.wav and test*.wav).', d(k).name);
        continue;
    end
    data(end+1).name = d(k).name;                    %#ok<AGROW>
    data(end).enroll = readAll(ef, cfg);
    data(end).test   = readAll(tf, cfg);
end
end

function sigs = readAll(files, cfg)
sigs = cell(1, numel(files));
for k = 1:numel(files)
    [y, fs] = audioread(fullfile(files(k).folder, files(k).name));
    y = y(:, 1);
    if fs ~= cfg.fs
        % Sampling-rate conversion by linear interpolation [Exp 3]. Record at 16 kHz
        % when possible: down-sampling without an anti-alias filter causes aliasing.
        warning('evaluateDataset:fs', '%s: fs = %d Hz, resampled to %d Hz.', files(k).name, fs, cfg.fs);
        tNew = (0:floor((numel(y)-1) * cfg.fs / fs))' / cfg.fs;
        y = interp1((0:numel(y)-1)' / fs, y, tNew, 'linear', 0);
    end
    sigs{k} = y;
end
end

function [D, labels] = scoreMatrix(data, cfg, snrDb, noisyEnrol, cache, seed)
%SCOREMATRIX  Distance of every test utterance (rows) to every enrolled model (columns).
N = numel(data);
rng(seed);                                       % same noise samples in every condition
models = trainModels(data, cfg, snrDb, noisyEnrol, cache);
nT     = sum(arrayfun(@(s) numel(s.test), data));
D      = zeros(nT, N);
labels = zeros(nT, 1);
t = 0;
for s = 1:N
    for k = 1:numel(data(s).test)
        y = addNoise(data(s).test{k}, snrDb);
        F = extractFeatures(y, cfg);
        t = t + 1;
        labels(t) = s;
        if F.ok
            D(t, :) = scoreModels(F.mfcc, models, cfg);
        else
            D(t, :) = Inf;                       % unusable recording: always rejected
        end
    end
end
end

function models = trainModels(data, cfg, snrDb, noisyEnrol, cache)
useCache = ~noisyEnrol || isinf(snrDb);          % clean enrolment is re-used between runs
key = sprintf('%s_L%d', cfg.method, cfg.maLen);
if useCache && isKey(cache, key)
    models = cache(key);
    return;
end
N = numel(data);
models = cell(1, N);
for s = 1:N
    feats = {};
    for k = 1:numel(data(s).enroll)
        y = data(s).enroll{k};
        if noisyEnrol, y = addNoise(y, snrDb); end
        F = extractFeatures(y, cfg);
        if F.ok, feats{end+1} = F.mfcc; end      %#ok<AGROW>
    end
    if isempty(feats)
        error('evaluateDataset:enrol', 'Speaker "%s": no usable enrolment audio.', data(s).name);
    end
    models{s} = trainModel(feats, cfg, data(s).name);
end
models = [models{:}];
if useCache, cache(key) = models; end
end

function y = addNoise(x, snrDb)
%ADDNOISE  White Gaussian noise at a given SNR.  [Exp 4]
%   SNR = 10*log10(Ps/Pn)  ->  Pn = Ps / 10^(SNR/10);  w = sqrt(Pn) * randn
x = x(:);
if isinf(snrDb), y = x; return; end
Ps = mean((x - mean(x)).^2);                     % signal power of the whole recording
Pn = Ps / 10^(snrDb / 10);
y  = x + sqrt(Pn) * randn(numel(x), 1);
end

% ---- statistics ----------------------------------------------------------

function [gen, imp] = trialScores(D, labels, S)
%TRIALSCORES  Verification trials: every test utterance claims every user in S.
DS    = D(:, S);
isGen = labels(:) == S(:)';
gen   = DS(isGen);                               % claimant = the true speaker
imp   = DS(~isGen);                              % claimant = someone else (incl. unknown speakers)
end

function [eerVal, tauEER, tauAxis, FAR, FRR] = errorCurves(gen, imp)
%ERRORCURVES  FAR / FRR over a threshold axis. Accept iff distance < tau.
top     = max([gen(isfinite(gen)); imp(isfinite(imp))]);
tauAxis = linspace(0, 1.2 * top, 400);
FRR     = mean(gen(:) >= tauAxis, 1);            % genuine rejected
FAR     = mean(imp(:) <  tauAxis, 1);            % impostor accepted
gap     = abs(FAR - FRR);
ties    = find(gap == min(gap));                 % middle of the flat optimum, not its edge
i       = ties(ceil(numel(ties) / 2));
eerVal  = (FAR(i) + FRR(i)) / 2;
tauEER  = tauAxis(i);
end

function [idRate, rejRate] = openSetID(D, labels, S, tau)
%OPENSETID  Enrolled set S. Probes of enrolled users must be identified AND accepted;
%   probes of all other speakers (unknown) must be rejected.
DS = D(:, S);
[dMin, iMin] = min(DS, [], 2);
pred  = S(iMin);  pred = pred(:);
inSet = ismember(labels(:), S);
ok    = pred == labels(:) & dMin < tau;
idRate = mean(ok(inSet));
if any(~inSet), rejRate = mean(dMin(~inSet) >= tau); else, rejRate = NaN; end
end

%% ========================================================================
%  PART 12 : EVALUATION PLOTS
%% ========================================================================

function plotCore(R)
f  = figure('Name', 'Evaluation - core results', 'NumberTitle', 'off', 'Position', [60 50 1200 760]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%d speakers  |  EER = %.1f%% at tau = %.2f', R.numSpeakers, 100*R.eer, R.tauEER));

% (a) accuracy / FAR / FRR vs threshold
ax = nexttile(tl);
plot(ax, R.tauAxis, R.balAcc, 'LineWidth', 1.8, 'DisplayName', 'Balanced accuracy'); hold(ax, 'on');
plot(ax, R.tauAxis, 100*R.FAR, '--', 'LineWidth', 1.4, 'DisplayName', 'FAR');
plot(ax, R.tauAxis, 100*R.FRR, '--', 'LineWidth', 1.4, 'DisplayName', 'FRR');
plot(ax, R.tauEER, 100*R.eer, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', sprintf('EER = %.1f%%', 100*R.eer));
xline(ax, R.tau, ':k', 'tau', 'HandleVisibility', 'off');
hold(ax, 'off'); grid(ax, 'on'); ylim(ax, [0 100]); legend(ax, 'Location', 'best');
xlabel(ax, 'Threshold tau (max mean Euclidean distance)'); ylabel(ax, '%');
title(ax, 'Accuracy, FAR and FRR vs threshold');

% (b) confusion matrix
ax = nexttile(tl);
CM = R.CM;
imagesc(ax, CM); axis(ax, 'image');
colormap(ax, [linspace(1, 0.15, 64)', linspace(1, 0.45, 64)', linspace(1, 0.80, 64)']);
for i = 1:2
    for j = 1:2
        if CM(i, j) > 0.5 * max(CM(:)), c = 'w'; else, c = 'k'; end
        text(ax, j, i, sprintf('%d\n(%.1f%%)', CM(i, j), 100 * CM(i, j) / sum(CM(i, :))), ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12, 'Color', c);
    end
end
ax.XTick = [1 2]; ax.XTickLabel = {'Accept', 'Reject'};
ax.YTick = [1 2]; ax.YTickLabel = {'Genuine', 'Impostor'};
xlabel(ax, 'System decision'); ylabel(ax, 'Actual');
title(ax, sprintf('Confusion matrix (tau = %.2f):  FAR = %.1f%%,  FRR = %.1f%%', R.tau, ...
    100*CM(2,1)/sum(CM(2,:)), 100*CM(1,2)/sum(CM(1,:))));

% (c) open-set identification vs number of enrolled users
ax = nexttile(tl);
plot(ax, R.userCounts, R.idRate, '-o', 'LineWidth', 1.6, 'DisplayName', 'Enrolled speakers identified + accepted');
hold(ax, 'on');
plot(ax, R.userCounts, R.rejRate, '-s', 'LineWidth', 1.6, 'DisplayName', 'Unknown speakers rejected');
hold(ax, 'off'); grid(ax, 'on'); ylim(ax, [0 100]); legend(ax, 'Location', 'best');
if numel(R.userCounts) <= 20, xticks(ax, R.userCounts); end
xlabel(ax, 'Number of enrolled users'); ylabel(ax, 'Rate (%)');
title(ax, 'Open-set identification vs number of users');

% (d) genuine / impostor distance distributions
ax = nexttile(tl);
top   = max([R.gen(isfinite(R.gen)); R.imp(isfinite(R.imp))]);
edges = linspace(0, 1.05 * top, 31);
histogram(ax, R.gen, edges, 'Normalization', 'probability', 'FaceAlpha', 0.65, 'DisplayName', 'Genuine');
hold(ax, 'on');
histogram(ax, R.imp, edges, 'Normalization', 'probability', 'FaceAlpha', 0.65, 'DisplayName', 'Impostor');
xline(ax, R.tau, '--k', 'tau', 'HandleVisibility', 'off');
hold(ax, 'off'); grid(ax, 'on'); legend(ax, 'Location', 'best');
xlabel(ax, 'Mean Euclidean distance'); ylabel(ax, 'Relative frequency');
title(ax, 'Genuine vs impostor distances');
end

function plotRobustness(R)
f  = figure('Name', 'Evaluation - noise and filter length', 'NumberTitle', 'off', 'Position', [100 80 1300 480]);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) accuracy vs SNR
ax = nexttile(tl);
xs = R.snrList;
xs(isinf(xs)) = max(xs(isfinite(xs))) + 10;
plot(ax, xs, R.balSNR(1, :), '-o', 'LineWidth', 1.6, 'DisplayName', 'No MA filter'); hold(ax, 'on');
plot(ax, xs, R.balSNR(2, :), '-s', 'LineWidth', 1.6, 'DisplayName', sprintf('MA filter, L = %d', R.maVals(2)));
hold(ax, 'off'); grid(ax, 'on'); ylim(ax, [0 100]); legend(ax, 'Location', 'southeast');
lbl = arrayfun(@(v) num2str(v), R.snrList, 'UniformOutput', false);
lbl(isinf(R.snrList)) = {'clean'};
xticks(ax, xs); xticklabels(ax, lbl);
xlabel(ax, 'SNR (dB)'); ylabel(ax, 'Balanced accuracy at fixed tau (%)');
title(ax, 'Accuracy vs noise level');

% (b) accuracy vs MA length
ax = nexttile(tl);
hold(ax, 'on');
for s = 1:numel(R.maSNR)
    if isinf(R.maSNR(s)), nm = 'clean'; else, nm = sprintf('SNR = %g dB', R.maSNR(s)); end
    plot(ax, R.maList, R.accMA(s, :), '-o', 'LineWidth', 1.5, 'DisplayName', nm);
end
hold(ax, 'off'); grid(ax, 'on'); legend(ax, 'Location', 'best'); ylim(ax, [0 100]);
xlabel(ax, 'Moving-average length L (samples)'); ylabel(ax, 'Accuracy at optimal threshold (%)');
title(ax, 'Accuracy vs filter length (trade-off)');

% (c) text-independent frame matching vs mean-MFCC
ax = nexttile(tl);
b = bar(ax, R.eerMethod, 0.5);
b.FaceColor = 'flat'; b.CData = [0.85 0.45 0.35; 0.25 0.55 0.85];
xticks(ax, [1 2]); xticklabels(ax, {'Mean-MFCC vector', 'Frame matching'});
for k = 1:2
    text(ax, k, R.eerMethod(k), sprintf('%.1f%%', R.eerMethod(k)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
end
grid(ax, 'on'); ylabel(ax, 'EER (%)');
title(ax, 'Same-phrase test: content-sensitive vs text-independent');
end

function plotIdentification(R)
N = R.numSpeakers;
f  = figure('Name', 'Evaluation - identification confusion matrix', 'NumberTitle', 'off', ...
    'Position', [140 100 780 700]);
ax = axes(f);
imagesc(ax, R.idCM); axis(ax, 'image');
colormap(ax, [linspace(1, 0.15, 64)', linspace(1, 0.45, 64)', linspace(1, 0.80, 64)']);
if N <= 20
    for i = 1:N
        for j = 1:N
            if R.idCM(i, j) > 0
                if R.idCM(i, j) > 0.5 * max(R.idCM(:)), c = 'w'; else, c = 'k'; end
                text(ax, j, i, num2str(R.idCM(i, j)), 'HorizontalAlignment', 'center', ...
                    'Color', c, 'FontSize', 9);
            end
        end
    end
end
ax.XTick = 1:N;  ax.XTickLabel = R.speakerNames;  ax.XTickLabelRotation = 45;
ax.YTick = 1:N;  ax.YTickLabel = R.speakerNames;
ax.TickLabelInterpreter = 'none';
xlabel(ax, 'Identified as'); ylabel(ax, 'True speaker');
title(ax, sprintf('Closed-set identification (nearest model): accuracy = %.1f%%', R.idAcc));
colorbar(ax);
end

function plotFilterAnalysis(cfg, maList, maDemo)
%PLOTFILTERANALYSIS  The moving-average filter seen with the course tools.
%   (a) impulse response h[n]            [Exp 1, 2]
%   (b) pole-zero plot, always stable    [Exp 5, 6]
%   (c) magnitude response |H(f)| from a zero-padded FFT  [Exp 7, 8]
f  = figure('Name', 'Evaluation - filter analysis', 'NumberTitle', 'off', 'Position', [120 90 1300 450]);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) impulse response of the L-point moving average
ax = nexttile(tl);
h  = ones(maDemo, 1) / maDemo;
stem(ax, 0:maDemo-1, h, 'filled'); grid(ax, 'on'); ylim(ax, [0 1.1]);
xlabel(ax, 'n'); ylabel(ax, 'h[n]');
title(ax, sprintf('Impulse response, L = %d: h[n] = 1/L', maDemo));

% (b) pole-zero plot:  H(z) = (1/L) * sum_{k=0}^{L-1} z^-k
%     zeros: L-th roots of unity except z = 1 ;  poles: L-1 poles at z = 0 (FIR -> stable)
ax = nexttile(tl);
th = linspace(0, 2*pi, 400);
plot(ax, cos(th), sin(th), 'k:'); hold(ax, 'on');
z = roots(ones(1, maDemo));
plot(ax, real(z), imag(z), 'bo', 'MarkerSize', 8, 'LineWidth', 1.4);
plot(ax, 0, 0, 'rx', 'MarkerSize', 10, 'LineWidth', 1.8);
hold(ax, 'off'); axis(ax, 'equal'); grid(ax, 'on'); xlim(ax, [-1.5 1.5]); ylim(ax, [-1.5 1.5]);
xlabel(ax, 'Real'); ylabel(ax, 'Imaginary');
title(ax, sprintf('Pole-zero plot: %d zeros (o) on the unit circle, %d poles (x) at 0', maDemo-1, maDemo-1));

% (c) magnitude responses from a zero-padded FFT (Exp 8: zero padding = finer frequency grid)
ax = nexttile(tl);
nfft = 4096;
fAx  = (0:nfft/2-1) * cfg.fs / nfft;
hold(ax, 'on');
for L = maList(maList > 1)
    H = abs(fft(ones(L, 1) / L, nfft));
    plot(ax, fAx, 20*log10(H(1:nfft/2) + eps), 'LineWidth', 1.3, 'DisplayName', sprintf('MA, L = %d', L));
end
Hp = abs(fft([1; -cfg.preEmph], nfft));
plot(ax, fAx, 20*log10(Hp(1:nfft/2) + eps), 'k--', 'LineWidth', 1.3, 'DisplayName', 'Pre-emphasis');
xline(ax, cfg.fHigh, ':r', 'Mel band edge', 'HandleVisibility', 'off');
hold(ax, 'off'); grid(ax, 'on'); ylim(ax, [-40 8]); legend(ax, 'Location', 'southwest');
xlabel(ax, 'Frequency (Hz)'); ylabel(ax, '|H(f)| (dB)');
title(ax, 'Magnitude responses: -3 dB point of the MA filter is about 0.44 fs/L');
end

%% ========================================================================
%  PART 13 : GENERIC HELPERS
%% ========================================================================

function v = getopt(s, name, default)
%GETOPT  Optional-field lookup:  s.(name) if present, otherwise the default.
if isfield(s, name), v = s.(name); else, v = default; end
end

function b = makeButton(parent, col, label, color, callback)
b = uibutton(parent, 'push', 'Text', label, 'FontWeight', 'bold', ...
    'BackgroundColor', color, 'ButtonPushedFcn', callback);
b.Layout.Column = col;
end

function ax = makeAxes(parent, row, col, ttl, xl, yl)
ax = uiaxes(parent);
ax.Layout.Row    = row;
ax.Layout.Column = col;
decorate(ax, ttl, xl, yl);
end

function resetAxes(ax)
cla(ax);
legend(ax, 'off');
ax.XTickMode = 'auto';  ax.XTickLabelMode = 'auto';
ax.XLimMode  = 'auto';  ax.YLimMode = 'auto';
ax.XTickLabelRotation = 0;
end

function decorate(ax, ttl, xl, yl)
title(ax, ttl, 'Interpreter', 'none');
xlabel(ax, xl);
ylabel(ax, yl);
grid(ax, 'on');
end

function closeIfValid(h)
if ~isempty(h) && isvalid(h), close(h); end
end