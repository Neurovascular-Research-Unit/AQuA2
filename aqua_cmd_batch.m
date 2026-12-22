%% AQuA2 batch setup
%
%AQUA_CMD_BATCH Run AQuA2 batch processing.
%   AQUA_CMD_BATCH() uses cfg/batch.csv and cfg/parameters_for_batch.csv.
%   AQUA_CMD_BATCH(BATCHCONFIGFILE,PARAMETERCONFIGFILE) uses the supplied
%   CSV files instead. Pass [] for either argument to use its default.
%
% Read Me:
% Set pIn to a folder to recursively process every supported input file with
% Preset1. Leave pIn empty to use cfg/batch.csv instead.
% parameters_for_batch.csv defines reusable Preset1, Preset2, ... columns.
% In batch.csv, inputPath is required; outputPath is optional. Empty outputPath
% writes results to an input-name subfolder alongside its input file.

clc;
clearvars;
startup;  % initialize
warning('off', 'imageio:tiffutils:libtiffWarning');


%% Inputs and Outputs

defaultInputDir = '';
defaultOutputDir = '';

pIn = getenv('input_dir');  % Input folder. Leave empty to use cfg/batch.csv.
if isempty(pIn)
    error('An input directory is required.');
end

pOut = getenv('output_dir');
if isempty(pOut)
    error('An output directory is required.');
end

inputFile = getenv('input_file_path');
if ~isempty(inputFile)
    [inputDir, inputName, inputExt] = fileparts(inputFile);
    pIn = inputDir;
    explicitInputName = '';
else
    explicitInputName = '';
end

paramFile = getenv('param_file_path');
if isempty(pOut)
    error('A parameter file is required.');
end



batchSet.propMetric = true;         % extract propagation-related features
batchSet.networkFeatures = true;    % extract network features
batchSet.outputFeatureTable = true; % output feature table
batchSet.outputRisingMap = false;   % output one rising-map image per event
batchSet.outputZScoreStack = true;  % output z-score frames
batchSet.outputLabeledEventMask = true; % output labeled event-mask frames
batchSet.outputLabeledSuperEventMask = false; % output labeled superevent-mask frames
batchSet.outputResultMat = false; % output full AQuA2 .mat result file

batchSet.offloadLargeArrays = true; % save large intermediates to cache between stages
batchSet.offloadRoot = fullfile(pOut, '_cache');
batchSet.useParallel = envFlag('use_parallel', true);
batchSet.closePoolBeforeSpatial = envFlag('close_pool_before_spatial', true);
batchSet.closePoolBeforeFeatures = envFlag('close_pool_before_features', true);

batchSet.batchConfigFile = char(batchConfigFile);
batchSet.parameterConfigFile = char(parameterConfigFile);
configureParallelAutoCreate(batchSet.useParallel);


%% For cell boundary and landmark
pCell = getenv('cell_mask_path'); % cell boundary or 2D/3D mask path, if available
pLandmark = getenv('landmark_mask_path'); % landmark path, if available

bd = containers.Map;
bd('None') = [];
if ~isempty(pCell)
    bd('cell') = loadCellMask(pCell);
end
if ~isempty(pLandmark)
    landmark = load(pLandmark);
    bd('landmk') = landmark.bd0;
end

if ~exist(pOut, 'dir')
    mkdir(pOut);
end
if batchSet.offloadLargeArrays && ~exist(batchSet.offloadRoot, 'dir')
    mkdir(batchSet.offloadRoot);
end

if ~isempty(explicitInputName)
    files = dir(fullfile(pIn, explicitInputName));
    if isempty(files)
        error('InputNotFound', 'Input file not found: %s', fullfile(pIn, explicitInputName));
    end
else
    filesTIF = dir(fullfile(pIn, '*.tif'));
    filesTIFF = dir(fullfile(pIn, '*.tiff'));
    filesMAT = dir(fullfile(pIn, '*.mat'));
    files = [filesTIF; filesTIFF; filesMAT];
end




for fileIdx = 1:numel(files)
    f1 = files(fileIdx).name;
    offloadFile = struct();
    superEventTable1 = table();
    superEventTable2 = table();
    superEventTableGlo1 = table();
    superEventTableGlo2 = table();
    if batchSet.offloadLargeArrays
        cacheDir = tempname(batchSet.offloadRoot);
        mkdir(cacheDir);
        cacheCleanup = onCleanup(@() cleanupCache(cacheDir, true));
    else
        cacheDir = '';
    end

    %% load settings
    Y

    %% load data and metadata
    disp('LOADING RECORDING AND METADATA');
    [datOrg1,datOrg2,opts] = burst.prep1(pIn, f1, pIn, [], opts);
    opts.singleChannel = isempty(datOrg2);

    pMetadata = getenv('metadata_file_path');
    if ~isempty(pMetadata)
        [opts, ~] = util.overrideParamsFromMetadata(...
            opts, fullfile(pIn, f1), size(datOrg1), pMetadata);
    elseif ~envFlag('search_for_metadata_file', false)
        [opts, ~] = util.overrideParamsFromMetadata(...
            opts, fullfile(pIn, f1), size(datOrg1), '');
    else
        [opts, ~] = util.overrideParamsFromMetadata(...
            opts, fullfile(pIn, f1), size(datOrg1));
    end

    % adjust number of frames for baseline cut based on the number of slices
    opts = util.resolveBaselineCutSamples(opts, size(datOrg1, 4));

    %% preprocessing
    disp('STARTING PREPROCESSING');

    disp('\tMotion correction setting:')
    if opts.registrateCorrect == 2
        disp('\t\tPerforming image registration for motion correction');
        [datOrg1,datOrg2] = reg.regCrossCorrelation(datOrg1,datOrg2);
    elseif opts.registrateCorrect == 3
        disp('\t\tPerforming image registration for motion correction');
        if opts.singleChannel
            [datOrg1,datOrg2] = reg.regCrossCorrelation(datOrg1,datOrg2);
        else
            [datOrg2,datOrg1] = reg.regCrossCorrelation(datOrg2,datOrg1);
        end
    else
        disp('\t\tSkipping image registration')
    end

    disp('\tBleach correction setting:')
    if opts.bleachCorrect==2
        disp('\t\tBleach correcting the recording globally');
        [datOrg1] = pre.bleach_correct(datOrg1);
        if (~opts.singleChannel)
            [datOrg2] = pre.bleach_correct(datOrg2);
        end
    elseif opts.bleachCorrect==3
        disp('\t\tBleach correcting the recording grouped-voxel-wise');
        [datOrg1] = pre.bleach_correct2(datOrg1,opts);
        if ~opts.singleChannel
            [datOrg2] = pre.bleach_correct2(datOrg2,opts);
        end
    else
        disp('\t\tSkipping bleach correction')
    end
    opts.sz = size(datOrg1);
    sz = opts.sz;

    %% noise estimation and baseline estimation
    disp('\tEstimating noise and baseline fluorescence for z-score normalization');
    evtSpatialMask = true(sz(1:3));
    if bd.isKey('cell')
        evtSpatialMask = cellMaskToEventSpatialMask(bd('cell'), sz(1:3));
        if ~iscell(bd('cell'))
            bd('cell') = evtSpatialMask;
        end
    end

    [dF1,opts] = pre.baselineRemoveAndNoiseEstimation(datOrg1, opts, evtSpatialMask, 1);
    opts.maxdF1 = min(100, max(dF1(:)));
    if ~opts.singleChannel
        [dF2, opts] = pre.baselineRemoveAndNoiseEstimation(datOrg2, opts, evtSpatialMask, 2);
        opts.maxdF2 = min(100, max(dF2(:)));
    else
        dF2 = [];
    end

    %% active region detection
    disp('STARTING ACTIVE REGION DETECTION');
    arLst1 = act.acDetect(dF1, opts, evtSpatialMask, 1);
    if ~opts.singleChannel
        arLst2 = act.acDetect(dF2, opts, evtSpatialMask, 2); % foreground and seed detection
    else
        arLst2 = [];
    end

    %% temporal segmentation
    disp('STARTING TEMPORAL SEGMENTATION');
    opts.step = 0.5;
    if opts.needTemp
        [seLst1, subEvtLst1, seLabel1, majorInfo1, opts, ~, ~, ~] = ...
            se.seDetection(dF1, datOrg1, arLst1, opts);
        if ~opts.singleChannel
            [seLst2, subEvtLst2, seLabel2, majorInfo2, opts, ~, ~, ~] = ...
                se.seDetection(dF2, datOrg2, arLst2, opts);
        else
            seLst2 = [];
            subEvtLst2 = [];
        end
    else
        seLst1 = arLst1;
        seLst2 = arLst2;
        subEvtLst1 = arLst1;
        subEvtLst2 = arLst2;
        seLabel1 = 1:numel(seLst1);
        seLabel2 = 1:numel(seLst2);
        majorInfo1 = se.getMajority_Ac(seLst1, seLst1, dF1, opts);
        majorInfo2 = se.getMajority_Ac(seLst2, seLst2, dF2, opts);
    end

    %% spatial segmentation
    disp('STARTING SPATIAL SEGMENTATION');
    if opts.needSpa
        if batchSet.closePoolBeforeSpatial
            closeParallelPool('before local spatial segmenntation');
        end

        [riseLst1, datR1, evt1, ~, eventParentSuperEventId1] = ...
            evt.se2evtTop(dF1,seLst1,subEvtLst1,seLabel1,majorInfo1,opts);
        if ~opts.singleChannel
            [riseLst2, datR2, evt2, ~, eventParentSuperEventId2] = ...
                evt.se2evtTop(dF2,seLst2,subEvtLst2,seLabel2,majorInfo2,opts);
        else
            evt2 = [];
            datR2 = [];
            riseLst2 = [];
        end
    else
        evt1 = seLst1;
        evt2 = seLst2;
        eventParentSuperEventId1 = (1:numel(seLst1))';
        eventParentSuperEventId2 = (1:numel(seLst2))';
        datR1 = 255 * uint8(ones(size(datOrg1)));
        if opts.singleChannel
            datR2 = [];
        else
            datR2 = 255 * uint8(ones(size(datOrg1)));
        end
        riseLst1 = [];
        riseLst2 = [];
    end

    [~, name] = fileparts(f1);
    if numel(files) > 1
        pOutEach = fullfile(pOut, [name, '_results']);
    else
        pOutEach = pOut;
    end
    if ~exist(pOutEach, 'dir')
        mkdir(pOutEach);
    end

    needsDatRLater = opts.propMetric || opts.networkFeatures;
    if batchSet.offloadLargeArrays && needsDatRLater
        offloadFile.datR1 = fullfile(cacheDir, 'datR1.mat');
        save(offloadFile.datR1, 'datR1', '-v7.3');
        clear datR1;
        if ~opts.singleChannel
            offloadFile.datR2 = fullfile(cacheDir, 'datR2.mat');
            save(offloadFile.datR2, 'datR2', '-v7.3');
            clear datR2
        end
    elseif ~needsDatRLater
        clear datR1 datR2;
    end

    if batchSet.outputLabeledSuperEventMask
        disp('Saving super-event mask...');
        writeLabeledFrameSequence( ...
            seLst1, opts.sz(1:3), opts.sz(4), pOut_each, ...
            [name, '_AQuA2_SuperLabel_Frame']);
        if ~opts.singleChannel
            writeLabeledFrameSequence( ...
                seLst2, opts.sz(1:3), opts.sz(4), pOut_each, ...
                [name, '_AQuA2_Ch2_SuperLabel_Frame']);
        end
    end

    if batchSet.outputFeatureTable
        validateSuperEventParentMap( ...
            eventParentSuperEventId1, evt1, numel(seLst1), ...
            'local channel 1');
        superEventTable1 = fea.getSuperEventFeatureTable( ...
            dF1, seLst1, seLabel1, eventParentSuperEventId1, opts, 1);
        if ~opts.singleChannel
            validateSuperEventParentMap( ...
                eventParentSuperEventId2, evt2, numel(seLst2), ...
                'local channel 2');
            superEventTable2 = fea.getSuperEventFeatureTable( ...
                dF2, seLst2, seLabel2, eventParentSuperEventId2, opts, 2);
        end
    end

    clear arLst1 arLst2 seLst1 seLst2 subEvtLst1 subEvtLst2 seLabel1 seLabel2 majorInfo1 majorInfo2;

    if batchSet.outputBinaryEventMask || batchSet.outputLabeledEventMask
        disp('Saving event mask...');
        frameSize = opts.sz(1:3);
        frameVoxelCount = prod(frameSize);

        for tt = 1:opts.sz(4)
            if batchSet.outputBinaryEventMask
                mskFrame = false(frameSize);
            end
            if batchSet.outputLabeledEventMask
                lblFrame = zeros(frameSize, 'uint32');
            end

            frameStart = (tt - 1) * frameVoxelCount + 1;
            frameStop = tt * frameVoxelCount;
            for ii = 1:numel(evt1)
                eventIdx = evt1{ii};
                eventFrameIdx = eventIdx(eventIdx >= frameStart & eventIdx <= frameStop) - frameStart + 1;
                if isempty(eventFrameIdx)
                    continue;
                end
                if batchSet.outputBinaryEventMask
                    mskFrame(eventFrameIdx) = true;
                end
                if batchSet.outputLabeledEventMask
                    lblFrame(eventFrameIdx) = uint32(ii);
                end
            end

            if batchSet.outputBinaryEventMask
                io.writeTiffSeq( ...
                    fullfile(pOut_each, [name, '_AQuA2_Mask_Frame', num2str(tt), '.tif']), ...
                    mskFrame, ...
                    8);
            end
            if batchSet.outputLabeledEventMask
                io.writeTiffSeq( ...
                    fullfile(pOut_each, [name, '_AQuA2_Label_Frame', num2str(tt), '.tif']), ...
                    lblFrame, ...
                    32);
            end
        end
        clear mskFrame lblFrame eventIdx eventFrameIdx;
    end

    if batchSet.outputZScoreStack
        disp('Saving z-score stack...');
        for tt = 1:opts.sz(4)
            io.writeTiffSeq( ...
                fullfile(pOut_each, [name, '_AQuA2_ZScore_Frame', num2str(tt), '.tif']), ...
                single(dF1(:,:,:,tt)), ...
                32);
        end
    end



    %% global signal detection
    if(opts.detectGlo)
        gloOpts = opts;
        gloOpts.minDur = opts.gloDur;
        sz = opts.sz;

        %%% channel 1
        disp('GLOBAL SIGNAL DETECTION — Channel 1');

        fprintf('\tRemoving detected local events...\n')
        dF_glo1 = glo.removeDetected(dF1, evt1);

        %%% active region
        disp('\tACTIVE REGION DETECTION — Channel 1')
        gloArLst1 = act.acDetect(dF_glo1, gloOpts, evtSpatialMask, 1);  % foreground and seed detection

        %%% temporal segmentation
        if opts.needTemp
            disp('\tTEMPORAL SEGMENTATION — Channel 1')
            [gloSeLst1, gloSubEvtLst1, gloSeLabel1, gloMajorInfo1, gloOpts, ~, ~, ~] = ...
                se.seDetection(dF_glo1, datOrg1, gloArLst1, gloOpts);
        else
            gloSeLst1 = gloArLst1;
            gloSubEvtLst1 = gloArLst1;
            gloSeLabel1 = 1:numel(gloSeLst1);
            gloMajorInfo1 = se.getMajority_Ac(gloSeLst1, gloSeLst1, dF_glo1, gloOpts);
        end

        %%% spatial segmentation
        if opts.needSpa
            disp('\tSPATIAL SEGMENTATION — Channel 1')
            if batchSet.closePoolBeforeSpatial
                closeParallelPool('before channel 1 global spatial segmentation');
            end
            [gloRiseLst1, gloDatR1, gloEvt1, ~, gloEventParentSuperEventId1] = ...
                evt.se2evtTop(dF_glo1, gloSeLst1, gloSubEvtLst1, gloSeLabel1, gloMajorInfo1, gloOpts);
        else
            gloDatR1 = [];
            gloEvt1 = gloSeLst1;
            gloEventParentSuperEventId1 = (1:numel(gloSeLst1))';
            gloRiseLst1 = [];
        end

        if batchSet.outputFeatureTable
            % retain only the compact table after releasing this residual dF
            validateSuperEventParentMap(...
                gloEventParentSuperEventId1, gloEvt1, ...
                numel(gloSeLst1), 'global channel 1');
            superEventTableGlo1 = fea.getSuperEventFeatureTable(...
                dF_glo1, gloSeLst1, gloSeLabel1, gloEventParentSuperEventId1, gloOpts, 1);
        end
        clear dF_glo1;

        if ~opts.singleChannel
            %%% channel 2
            disp('GLOBAL SIGNAL DETECTION — Channel 2');

            fprintf('\tRemove detected local events ...\n')
            dF_glo2 = glo.removeDetected(dF2, evt2);

            %%% active region
            disp('\tACTIVE REGION DETECTION — Channel 2')
            gloArLst2 = act.acDetect(dF_glo2, gloOpts, evtSpatialMask, 1);  % foreground and seed detection

            %%% temporal segmentation
            if opts.needTemp
                disp('\tTEMPORAL SEGMENTATION — Channel 2');
                [gloSeLst2, gloSubEvtLst2, gloSeLabel2, gloMajorInfo2, gloOpts, ~, ~, ~] = ...
                    se.seDetection(dF_glo2, datOrg2, gloArLst2, gloOpts);
            else
                gloSeLst2 = gloArLst2;
                gloSubEvtLst2 = gloArLst2;
                gloSeLabel2 = 1:numel(gloSeLst2);
                gloMajorInfo2 = se.getMajority_Ac(gloSeLst2, gloSeLst2, dF_glo2, gloOpts);
            end

            %%% spatial segmentation
            if opts.needSpa
                disp('\tSPATIAL SEGMENTATION — Channel 2');
                if batchSet.closePoolBeforeSpatial
                    closeParallelPool('before channel 2 global spatial segmentation');
                end
                [gloRiseLst2, gloDatR2, gloEvt2, ~, gloEventParentSuperEventId2] = ...
                    evt.se2evtTop(dF_glo2, gloSeLst2, gloSubEvtLst2, gloSeLabel2, gloMajorInfo2, gloOpts);
            else
                gloDatR2 = [];
                gloEvt2 = gloSeLst2;
                gloRiseLst2 = [];
            end

            if batchSet.outputFeatureTable
                % retain only the compact table after releasing this residual dF
                validateSuperEventParentMap(...
                    gloEventParentSuperEventId2, gloEvt2, ...
                    numel(gloSeLst2), 'global channel 2');
                superEventTableGlo2 = fea.getSuperEventFeatureTable(...
                    dF_glo2, gloSeLst2, gloSeLabel2, gloEventParentSuperEventId2, gloOpts, 2);
            end
            clear dF_glo2;
        else
            gloEvt2 = [];
            gloDatR2 = [];
            gloEventParentSuperEventId2 = (1:numel(gloSeLst2))';
            gloRiseLst2 = [];
        end
    else
        gloEvt1 = [];
        gloDatR1 = [];
        gloRiseLst1 = [];
        gloEvt2 = [];
        gloDatR2 = [];
        gloRiseLst2 = [];
    end

    if batchSet.outputResultMat
        if batchSet.offloadLargeArrays
            offloadFile.dF1 = fullfile(cacheDir, 'dF1.mat');
            save(offloadFile.dF1, 'dF1', '-v7.3');
            clear dF1;
            if ~opts.singleChannel
                offloadFile.dF2 = fullfile(cacheDir, 'dF2.mat');
                save(offloadFile.dF2, 'dF2', '-v7.3');
                clear dF2;
            end
        end
    else
        clear dF1 dF2;
    end

    needsGloDatRLater = opts.detectGlo && (opts.propMetric || opts.networkFeatures);
    if batchSet.offloadLargeArrays && needsGloDatRLater
        if ~isempty(gloDatR1)
            offloadFile.gloDatR1 = fullfile(cacheDir, 'gloDatR1.mat');
            save(offloadFile.gloDatR1, 'gloDatR1', '-v7.3');
            clear gloDatR1;
        end
        if ~opts.singleChannel && ~isempty(gloDatR2)
            offloadFile.gloDatR2 = fullfile(cacheDir, 'gloDatR2.mat');
            save(offloadFile.gloDatR2, 'gloDatR2', '-v7.3');
            clear gloDatR2;
        end
    elseif ~needsGloDatRLater
        clear gloDatR1 gloDatR2;
    end
    clear gloOpts gloArLst1 gloArLst2 gloSeLst1 gloSeLst2 gloSubEvtLst1 gloSubEvtLst2;
    clear gloSeLabel1 gloSeLabel2 gloMajorInfo1 gloMajorInfo2;



    %% feature extraction
    if batchSet.closeParallelPoolBeforeFeature
        closeParallelPool('before feature extraction');
    end

    disp('FEATURE EXTRACTION');
    opts.stdMapOrg = opts.stdMapOrg1;
    opts.maxValueDat = opts.maxValueDat1;
    opts.minValueDat = opts.minValueDat1;
    opts.tempVarOrg = opts.tempVarOrg1;
    opts.correctPars = opts.correctPars1;
    [fts1, dffMat1, dMat1, dffAlignedMat1] = fea.getFeaturesTop(datOrg1, evt1, opts);
    fts1.channel = 1;

    if ~isempty(gloEvt1)
        [ftsGlo1, ~, ~, dffAlignedMatGlo1] = fea.getFeaturesTop(datOrg1, gloEvt1, opts);
        ftsGlo1.channel = 1;
    else
        ftsGlo1 = [];
        dffAlignedMatGlo1 = [];
    end

    if ~opts.singleChannel
        opts.stdMapOrg = opts.stdMapOrg2;
        opts.maxValueDat = opts.maxValueDat2;
        opts.minValueDat = opts.minValueDat2;
        opts.tempVarOrg = opts.tempVarOrg2;
        opts.correctPars = opts.correctPars2;
        [fts2, ~, ~, dffAlignedMat2] = fea.getFeaturesTop(datOrg2, evt2, opts);
        fts2.channel = 2;
        if ~isempty(gloEvt2)
            [ftsGlo2, ~, ~, dffAlignedMatGlo2] = fea.getFeaturesTop(datOrg2, gloEvt2, opts);
            ftsGlo2.channel = 2;
        else
            ftsGlo2 = [];
            dffAlignedMatGlo2 = [];
        end
    else
        fts2 = [];
        dffMat2 = [];
        dMat2 = [];
        dffAlignedMat2 = [];
        ftsGlo2 = [];
        dffMatGlo2 = [];
        dMatGlo2 = [];
        dffAlignedMatGlo2 = [];
    end

    needsDatOrgLater = batchSet.outputResultMat;
    if batchSet.offloadLargeArrays && needsDatOrgLater
        offloadFile.datOrg1 = fullfile(cacheDir, 'datOrg1.mat');
        save(offloadFile.datOrg1, 'datOrg1', '-v7.3');
        clear datOrg1;
        if ~opts.singleChannel
            offloadFile.datOrg2 = fullfile(cacheDir, 'datOrg2.mat');
            save(offloadFile.datOrg2, 'datOrg2', '-v7.3');
            clear datOrg2;
        end
    elseif ~needsDatOrgLater
        clear datOrg1 datOrg2;
    end

    if batchSet.outputResultMat
        if batchSet.offloadLargeArrays
            offloadFile.dffMat1 = fullfile(cacheDir, 'dffMat1.mat');
            offloadFile.dMat1 = fullfile(cacheDir, 'dMat1.mat');
            save(offloadFile.dffMat1, 'dffMat1', '-v7.3');
            save(offloadFile.dMat1, 'dMat1', '-v7.3');
            clear dffMat1 dMat1;
            if ~opts.singleChannel
                offloadFile.dffMat2 = fullfile(cacheDir, 'dffMat2.mat');
                offloadFile.dMat2 = fullfile(cacheDir, 'dMat2.mat');
                save(offloadFile.dffMat2, 'dffMat2', '-v7.3');
                save(offloadFile.dMat2, 'dMat2', '-v7.3');
                clear dffMat2 dMat2;
            end
        end
    else
        clear dffMat1 dMat1 dffMat2 dMat2;
    end



    %% propagation features
    if opts.propMetric
        disp('PROPAGATION FEATURE EXTRACTION');

        if ~exist('datR1', 'var') && isfield(offloadFile, 'datR1')
            disp('\tLoading in RAW Channel 1 data');
            load(offloadFile.datR1, 'datR1');
        end
        if ~opts.singleChannel && ~exist('datR2', 'var') && isfield(offloadFile, 'datR2')
            disp('\tLoading in RAW Channel 2 data');
            load(offloadFile.datR2, 'datR2');
        end
        if ~isempty(gloEvt1) && ~exist('gloDatR1', 'var') && isfield(offloadFile, 'gloDatR1')
            disp('\tLoading in RAW Channel 1 global data');
            load(offloadFile.gloDatR1, 'gloDatR1');
        end
        if ~opts.singleChannel && ~isempty(gloEvt2) && ~exist('gloDatR2', 'var') && isfield(offloadFile, 'gloDatR2')
            disp('\tLoading in RAW Channel 2 global data');
            load(offloadFile.gloDatR2, 'gloDatR2');
        end

        fts1 = fea.getFeaturesPropTop(datR1, evt1, fts1, opts);
        if ~isempty(gloEvt1)
            ftsGlo1 = fea.getFeaturesPropTop(gloDatR1, gloEvt1, ftsGlo1, opts);
        end
        if ~opts.singleChannel
            fts2 = fea.getFeaturesPropTop(datR2, evt2, fts2, opts);
            if ~isempty(gloEvt2)
                ftsGlo2 = fea.getFeaturesPropTop(gloDatR2, gloEvt2, ftsGlo2, opts);
            end
        end
    end



    %% network features
    if opts.networkFeatures
        disp('NETWORK FEATURE EXTRACTION');

        if ~exist('datR1', 'var') && isfield(offloadFile, 'datR1')
            load(offloadFile.datR1, 'datR1');
        end
        if ~opts.singleChannel && ~exist('datR2', 'var') && isfield(offloadFile, 'datR2')
            load(offloadFile.datR2, 'datR2');
        end
        if ~isempty(gloEvt1) && ~exist('gloDatR1', 'var') && isfield(offloadFile, 'gloDatR1')
            load(offloadFile.gloDatR1, 'gloDatR1');
        end
        if ~opts.singleChannel && ~isempty(gloEvt2) && ~exist('gloDatR2', 'var') && isfield(offloadFile, 'gloDatR2')
            load(offloadFile.gloDatR2, 'gloDatR2');
        end

        %region, landmark, network and save results
        btSt.filterMsk1 = true(numel(evt1), 1);
        btSt.filterMsk2 = true(numel(evt2), 1);

        fts1 = fea.getNetworkFeatures(datR1,evt1,fts1, btSt, bd, opts);
        if ~isempty(gloEvt1)
            ftsGlo1 = fea.getNetworkFeatures(gloDatR1,gloEvt1,ftsGlo1, btSt, bd, opts);
        end
        if ~opts.singleChannel
            fts2 = fea.getNetworkFeatures(datR2,evt2,fts2, btSt, bd, opts);
            if ~isempty(gloEvt2)
                ftsGlo2 = fea.getNetworkFeatures(gloDatR2,gloEvt2,ftsGlo2, btSt, bd, opts);
            end
        end
    end

    if batchSet.offloadLargeArrays
        clear datR1 datR2 gloDatR1 gloDatR2;
    end




    %% feature table
    disp('CONSTRUCT FEATURE TABLE');
    if batchSet.outputFeatureTable
        if bd.isKey('landmk')
            bd1 = bd('landmk');
            if opts.sz(3) == 1
                lmkLst = cell(numel(bd1), 1);
                for ii = 1:numel(bd1)
                    lmkLst{ii} = bd1{ii}{1};
                end
            else
                lmkLst = [];
            end
        else
            lmkLst = [];
        end
        fpath = pOut_each;
        fname = [name, '_AQuA2'];

        ftTb1 = fea.withoutNetworkFeatureRows(fea.getFeatureTable00(fts1, lmkLst));
        if opts.detectGlo
            ftTbGlo1 = fea.withoutNetworkFeatureRows(fea.getFeatureTable00(ftsGlo1, lmkLst));
        else
            ftTbGlo1 = [];
        end
        if ~opts.singleChannel
            ftTb2 = fea.withoutNetworkFeatureRows(fea.getFeatureTable00(fts2, lmkLst));
            if opts.detectGlo
                ftTbGlo2 = fea.withoutNetworkFeatureRows(fea.getFeatureTable00(ftsGlo2, lmkLst));
            else
                ftTbGlo2 = [];
            end
        else
            ftTb2 = [];
            ftTbGlo2 = [];
        end

        measurementVariants = repmat(struct( ...
            'eventScope', '', ...
            'channel', 0, ...
            'features', [], ...
            'eventTable', table(), ...
            'superEventTable', table()), 0, 1);
        measurementVariant = struct();
        measurementVariant.eventScope = 'local';
        measurementVariant.channel = 1;
        measurementVariant.features = fts1;
        measurementVariant.eventTable = ftTb1;
        measurementVariant.superEventTable = superEventTable1;
        measurementVariants(end + 1) = measurementVariant;

        if opts.detectGlo
            measurementVariant.eventScope = 'global';
            measurementVariant.channel = 1;
            measurementVariant.features = ftsGlo1;
            measurementVariant.eventTable = ftTbGlo1;
            measurementVariant.superEventTable = superEventTableGlo1;
            measurementVariants(end + 1) = measurementVariant;
        end
        if ~opts.singleChannel
            measurementVariant.eventScope = 'local';
            measurementVariant.channel = 2;
            measurementVariant.features = fts2;
            measurementVariant.eventTable = ftTb2;
            measurementVariant.superEventTable = superEventTable2;
            measurementVariants(end + 1) = measurementVariant;
            if opts.detectGlo
                measurementVariant.eventScope = 'global';
                measurementVariant.channel = 2;
                measurementVariant.features = ftsGlo2;
                measurementVariant.eventTable = ftTbGlo2;
                measurementVariant.superEventTable = superEventTableGlo2;
                measurementVariants(end + 1) = measurementVariant;
            end
        end

        acquisitionContext = struct();
        acquisitionContext.imagePath = metadataImageFile;
        acquisitionContext.parameterFile = paramFile;
        fea.writeMeasurementWorkbook( ...
            fullfile(fpath, [fname, '_measurements.xlsx']), ...
            measurementVariants, opts, acquisitionContext);
        clear acquisitionContext measurementVariant measurementVariants;

        %% curves
        fea.outputCurves(dffAlignedMat1, fts1, dffAlignedMat2, fts2, opts, fpath, fname);
        if opts.detectGlo
            fea.outputCurves(dffAlignedMatGlo1, ftsGlo1, dffAlignedMatGlo2, ftsGlo2, opts, fpath, [fname, '_Glo']);
        end

        %% for each region
        fea.outputRegions(fts1, ftTb1, [], fts2, ftTb2, [], bd, opts, fpath, fname);
        if opts.detectGlo
            fea.outputRegions(ftsGlo1, ftTbGlo1, [], ftsGlo2, ftTbGlo2, [], bd, opts, fpath, fname);
        end
    end
    clear dffAlignedMat1 dffAlignedMat2 dffAlignedMatGlo1 dffAlignedMatGlo2;
    clear ftTb1 ftTb2 ftTbGlo1 ftTbGlo2 lmkLst bd1;

    %% export movie
    if batchSet.outputMovie
        if ~exist('datOrg1', 'var') && isfield(offloadFile, 'datOrg1')
            load(offloadFile.datOrg1, 'datOrg1');
        end
        if ~opts.singleChannel && ~exist('datOrg2', 'var') && isfield(offloadFile, 'datOrg2')
            load(offloadFile.datOrg2, 'datOrg2');
        end
        if ~exist('datR1', 'var') && isfield(offloadFile, 'datR1')
            load(offloadFile.datR1, 'datR1');
        end
        if ~opts.singleChannel && ~exist('datR2', 'var') && isfield(offloadFile, 'datR2')
            load(offloadFile.datR2, 'datR2');
        end

        if opts.sz(3) == 1
            ov1 = plt.regionMapWithData(evt1, datOrg1, 0.5, datR1);
            ov1 = double(ov1) / 255.0;
            if ~opts.singleChannel
                ov2 = plt.regionMapWithData(evt2, datOrg2, 0.5, datR2);
                ov2 = double(ov2) / 255.0;
                % io.writeTiffSeq(fullfile(pOut_each, [name, '_AQuA2_Movie.tif']), ov1, 8);
                % io.writeTiffSeq(fullfile(pOut_each, [name, '_AQuA2_Channel_2.tif']), ov2, 8);
            else
                % io.writeTiffSeq(fullfile(pOut_each, [name, '_AQuA2_Movie.tif']), ov1, 8);
            end
        else
            % 3D
            ov1 = plt.regionMapWithData(evt1, datOrg1, 0.5, datR1);
            % ov1 = double(ov1) / 255.0;
            for tt = 1:opts.sz(4)
                % io.writeTiffSeq(fullfile(pOut_each, [name, '_AQuA2_Frame', num2str(tt), '.tif']), ov1(:,:,:,:,tt), 8);
            end
            if ~opts.singleChannel
                ov2 = plt.regionMapWithData(evt2, datOrg2, 0.5, datR2);
                ov2 = double(ov2) / 255.0;
                for tt = 1:opts.sz(4)
                    % io.writeTiffSeq(fullfile(pOut_each, [name, '_AQuA2_Ch2_Frame', num2str(tt), '.tif']), ov2(:,:,:,:,tt), 8);
                end
            end
        end
    end
    if ~batchSet.outputResultMat
        clear datOrg1 datOrg2 datR1 datR2;
    elseif batchSet.offloadLargeArrays
        clear datOrg1 datOrg2 datR1 datR2;
    end

    %% save full AQuA result
    if batchSet.outputResultMat
        disp('Saving result...');
        if ~exist('datOrg1', 'var') && isfield(offloadFile, 'datOrg1')
            load(offloadFile.datOrg1, 'datOrg1');
        end
        if ~opts.singleChannel && ~exist('datOrg2', 'var') && isfield(offloadFile, 'datOrg2')
            load(offloadFile.datOrg2, 'datOrg2');
        end
        if ~exist('datOrg2', 'var')
            datOrg2 = [];
        end
        if ~exist('dF1', 'var') && isfield(offloadFile, 'dF1')
            load(offloadFile.dF1, 'dF1');
        end
        if ~opts.singleChannel && ~exist('dF2', 'var') && isfield(offloadFile, 'dF2')
            load(offloadFile.dF2, 'dF2');
        end
        if ~exist('dF2', 'var')
            dF2 = [];
        end
        if ~exist('dffMat1', 'var') && isfield(offloadFile, 'dffMat1')
            load(offloadFile.dffMat1, 'dffMat1');
        end
        if ~exist('dMat1', 'var') && isfield(offloadFile, 'dMat1')
            load(offloadFile.dMat1, 'dMat1');
        end
        if ~opts.singleChannel && ~exist('dffMat2', 'var') && isfield(offloadFile, 'dffMat2')
            load(offloadFile.dffMat2, 'dffMat2');
        end
        if ~opts.singleChannel && ~exist('dMat2', 'var') && isfield(offloadFile, 'dMat2')
            load(offloadFile.dMat2, 'dMat2');
        end
        if ~exist('dffMat2', 'var')
            dffMat2 = [];
        end
        if ~exist('dMat2', 'var')
            dMat2 = [];
        end
        res = struct();
        res.maxVal = opts.maxValueDat1;
        res.opts = opts;
        if opts.BitDepth == 8
            res.datOrg1 = uint8(datOrg1 * (opts.maxValueDat1 - opts.minValueDat1) + opts.minValueDat1);
            if ~isempty(datOrg2)
                res.datOrg2 = uint8(datOrg2 * (opts.maxValueDat2 - opts.minValueDat2) + opts.minValueDat2);
            else
                res.datOrg2 = [];
            end
        else
            res.datOrg1 = uint16(datOrg1 * (opts.maxValueDat1 - opts.minValueDat1) + opts.minValueDat1);
            if ~isempty(datOrg2)
                res.datOrg2 = uint16(datOrg2 * (opts.maxValueDat2 - opts.minValueDat2) + opts.minValueDat2);
            else
                res.datOrg2 = [];
            end
        end
        res.evt1 = evt1;
        res.evt2 = evt2;
        res.fts1 = fts1;
        res.fts2 = fts2;
        res.dffMat1 = dffMat1;
        res.dMat1 = dMat1;
        res.dffMat2 = dffMat2;
        res.dMat2 = dMat2;
        res.riseLst1 = riseLst1;
        res.riseLst2 = riseLst2;
        res.dF1 = dF1;
        res.dF2 = dF2;
        res.gloEvt1 = gloEvt1;
        res.gloEvt2 = gloEvt2;
        res.ftsGlo1 = ftsGlo1;
        res.ftsGlo2 = ftsGlo2;
        res.gloRiseLst1 = gloRiseLst1;
        res.gloRiseLst2 = gloRiseLst2;
        res.bd = bd;

        save(fullfile(pOut_each, [name, '_AQuA2.mat']), 'res', '-v7.3', '-nocompression');
        clear res;
    end

    clear datOrg1 datOrg2 dF1 dF2 datR1 datR2 gloDatR1 gloDatR2;
    clear evt1 evt2 fts1 fts2 ftsGlo1 ftsGlo2 riseLst1 riseLst2 gloEvt1 gloEvt2 gloRiseLst1 gloRiseLst2;
    clear eventParentSuperEventId1 eventParentSuperEventId2;
    clear gloEventParentSuperEventId1 gloEventParentSuperEventId2;
    clear superEventTable1 superEventTable2 superEventTableGlo1 superEventTableGlo2;
    clear dffMat1 dffMat2 dMat1 dMat2 offloadFile cacheDir;
    clear metadataImageFile explicitMetadataXml;
    clear cacheCleanup;
end

function bd0 = loadCellMask(maskPath)
[~, ~, ext] = fileparts(maskPath);
ext = lower(ext);
switch ext
    case '.mat'
        loadedMask = load(maskPath);
        if isfield(loadedMask, 'bd0')
            bd0 = loadedMask.bd0;
            if ~iscell(bd0) && (islogical(bd0) || isnumeric(bd0))
                bd0 = logical(bd0);
            end
            return;
        end
        bd0 = logical(loadMaskArrayFromMat(loadedMask, maskPath));
    case {'.tif', '.tiff'}
        bd0 = logical(squeeze(io.readTiffSeq(maskPath, false)));
    otherwise
        error('aqua_cmd_batch:UnsupportedCellMask', ...
            'Cell mask path must be a .mat, .tif, or .tiff file: %s', maskPath);
end
if ~islogical(bd0)
    bd0 = logical(bd0);
end
end

function maskArray = loadMaskArrayFromMat(loadedMask, maskPath)
preferredNames = {'mask', 'vessel_mask', 'cell_mask', 'bw', 'msk'};
for ii = 1:numel(preferredNames)
    name = preferredNames{ii};
    if isfield(loadedMask, name)
        maskArray = loadedMask.(name);
        validateMaskArray(maskArray, maskPath, name);
        return;
    end
end

fields = fieldnames(loadedMask);
candidateName = '';
for ii = 1:numel(fields)
    value = loadedMask.(fields{ii});
    if (islogical(value) || isnumeric(value)) && (ismatrix(value) || ndims(value) == 3)
        candidateName = fields{ii};
        break;
    end
end
if isempty(candidateName) && isscalar(fields)
    candidateName = fields{1};
end
if isempty(candidateName)
    error('aqua_cmd_batch:CellMaskVariableNotFound', ...
        ['%s must contain bd0 or a numeric/logical 2D or 3D mask variable named ', ...
        'mask, vessel_mask, cell_mask, bw, or msk.'], maskPath);
end

maskArray = loadedMask.(candidateName);
validateMaskArray(maskArray, maskPath, candidateName);
end

function validateMaskArray(maskArray, maskPath, variableName)
if ~(islogical(maskArray) || isnumeric(maskArray))
    error('aqua_cmd_batch:InvalidCellMaskVariable', ...
        'Mask variable %s in %s must be numeric or logical.', variableName, maskPath);
end
if ~(ismatrix(maskArray) || ndims(maskArray) == 3)
    error('aqua_cmd_batch:InvalidCellMaskDimensions', ...
        'Mask variable %s in %s must be a 2D or 3D array.', variableName, maskPath);
end
end

function evtSpatialMask = cellMaskToEventSpatialMask(bd0, targetSize)
targetSize = targetSize(1:3);
evtSpatialMask = true(targetSize);
if isempty(bd0)
    return;
end

if iscell(bd0)
    if targetSize(3) ~= 1
        error('aqua_cmd_batch:UnsupportedCellBoundaryMask', ...
            'Cell boundary list masks are only supported for 2D input.');
    end
    evtSpatialMask = false(targetSize);
    for ii = 1:numel(bd0)
        p0 = bd0{ii}{2};
        evtSpatialMask(p0) = true;
    end
    return;
end

if ~(islogical(bd0) || isnumeric(bd0))
    error('aqua_cmd_batch:InvalidCellMask', ...
        'Cell mask must be a cell boundary list or a numeric/logical 2D or 3D mask.');
end

bd0 = logical(bd0);
if ~isequal(normalizedSpatialSize(bd0), targetSize)
    bd0 = alignCellMaskToSpatialSize(bd0, targetSize);
end
evtSpatialMask = bd0;
end

function validateSuperEventParentMap(parentIds, eventList, nSuperEvents, context)
parentIds = double(parentIds(:));
if numel(parentIds) ~= numel(eventList)
    error('aqua_cmd_batch:SuperEventParentMapLengthMismatch', ...
        ['The %s final-event parent map contains %d IDs for %d final ' ...
        'events.'], context, numel(parentIds), numel(eventList));
end
if any(~isfinite(parentIds)) || any(parentIds ~= fix(parentIds)) || ...
        any(parentIds < 1) || any(parentIds > nSuperEvents)
    error('aqua_cmd_batch:InvalidSuperEventParentMap', ...
        ['The %s final-event parent map contains an ID outside the ' ...
        'valid range 1:%d.'], context, nSuperEvents);
end
end

function bd0 = alignCellMaskToSpatialSize(bd0, targetSize)
targetSize = targetSize(1:3);
maskSize = size(bd0);
if numel(maskSize) < 3
    maskSize(end+1:3) = 1;
end
if numel(maskSize) > 3 && any(maskSize(4:end) ~= 1)
    error('aqua_cmd_batch:CellMaskSizeMismatch', ...
        'Cell mask size [%s] does not match input spatial size [%s].', ...
        num2str(size(bd0)), num2str(targetSize));
end
maskSize = maskSize(1:3);
if isequal(maskSize, targetSize)
    return;
end
if maskSize(3) ~= targetSize(3) || any(maskSize(1:2) < targetSize(1:2))
    error('aqua_cmd_batch:CellMaskSizeMismatch', ...
        'Cell mask size [%s] does not match input spatial size [%s].', ...
        num2str(maskSize), num2str(targetSize));
end

cropStart = floor((maskSize(1:2) - targetSize(1:2)) ./ 2) + 1;
cropStop = cropStart + targetSize(1:2) - 1;
% warning('aqua_cmd_batch:CellMaskCenterCrop', ...
%     'Center-cropping cell mask from [%s] to [%s].', ...
%     num2str(maskSize), num2str(targetSize));
bd0 = bd0(cropStart(1):cropStop(1), cropStart(2):cropStop(2), :);
end

function maskSize = normalizedSpatialSize(mask)
maskSize = size(mask);
if numel(maskSize) < 3
    maskSize(end+1:3) = 1;
end
maskSize = maskSize(1:3);
end

function configureParallelAutoCreate(useParallel)
try
    settings = parallel.Settings;
    settings.Pool.AutoCreate = logical(useParallel);
catch err
    warning('aqua_cmd_batch:ParallelSettingsUnavailable', ...
        'Could not configure MATLAB parallel auto-create: %s', err.message);
end

if ~useParallel
    closeParallelPool('because AQUA_USE_PARALLEL=0');
end
end

function closeParallelPool(reason)
try
    pool = gcp('nocreate');
    if ~isempty(pool)
        fprintf('Closing MATLAB parallel pool %s.\n', reason);
        delete(pool);
    end
catch err
    warning('aqua_cmd_batch:ParallelPoolCloseFailed', ...
        'Could not close MATLAB parallel pool %s: %s', reason, err.message);
end
end

function cleanupcacheDir(cacheDir, deleteOffloadFiles)
if deleteOffloadFiles && exist(cacheDir, 'dir')
    try
        rmdir(cacheDir, 's');
    catch err
        warning('aqua_cmd_batch:cacheCleanupFailed', ...
            'Could not remove cache directory %s: %s', cacheDir, err.message);
    end
end
end

function value = envFlag(name, defaultValue)
rawValue = getenv(name);
if isempty(rawValue)
    value = defaultValue;
    return;
end
value = any(strcmpi(strtrim(rawValue), {'1', 'true', 'yes', 'on'}));
end

function writeLabeledFrameSequence(eventList, frameSize, numFrames, outputDir, filePrefix)
frameVoxelCount = prod(frameSize);
for tt = 1:numFrames
    lblFrame = zeros(frameSize, 'uint32');
    frameStart = (tt - 1) * frameVoxelCount + 1;
    frameStop = tt * frameVoxelCount;

    for ii = 1:numel(eventList)
        eventIdx = eventList{ii};
        eventFrameIdx = eventIdx(eventIdx >= frameStart & eventIdx <= frameStop) - frameStart + 1;
        if isempty(eventFrameIdx)
            continue;
        end
        lblFrame(eventFrameIdx) = uint32(ii);
    end

    io.writeTiffSeq( ...
        fullfile(outputDir, [filePrefix, num2str(tt), '.tif']), ...
        lblFrame, ...
        32);
end
end
