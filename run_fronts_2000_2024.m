function S = run_fronts_2000_2024(varargin)
%% ---------------- 参数与默认值 ----------------
P = inputParser;
addParameter(P,'outdir',            'figs', @ischar);
addParameter(P,'cache_fp',          'cache_FP_monthly.mat', @ischar);
addParameter(P,'cache_chl',         'cache_CHL_monthly.mat', @ischar);
addParameter(P,'cmems_dir',         '/path/to/data/', @ischar);
addParameter(P,'era5_uv_daily_nc',  '/path/to/data/', @ischar);

addParameter(P,'bbox',              struct('lon',[105 121],'lat',[15 24]));
addParameter(P,'years_recent',      [2020 2024], @(v)isnumeric(v)&&numel(v)==2);

addParameter(P,'alpha_fdr',         0.1, @isscalar);      % FDR
addParameter(P,'alpha_sig',         0.05, @isscalar);     % 单点显著性阈值（趋势/回归等）
addParameter(P,'Nmin_year',         8, @isscalar);        % 趋势有效年数
addParameter(P,'fp_thr',            0.25, @isscalar);

addParameter(P,'maxlag_mo',         9, @isscalar);
addParameter(P,'block_len',         3, @isscalar);
addParameter(P,'nboot',             1000, @isscalar);

addParameter(P,'doCMEMS',           true, @islogical);
addParameter(P,'doFrontCore',       true, @islogical);

% Monsoon index params
addParameter(P,'monsoon_box',        struct('lon',[105 121],'lat',[15 24]));
addParameter(P,'monsoon_q',          [25 75], @(v)isnumeric(v)&&numel(v)==2);

% ROI
rois_cfg = struct( ...
    'A', struct('name','Region A', 'lon',[110.45 116.5],   'lat',[20.2 23]), ...
    'B', struct('name','Region B', 'lon',[116.5 121],      'lat',[22 25]), ...
    'C', struct('name','Region C', 'lon',[110 112],        'lat',[18 20.2]), ...
    'D', struct('name','Region D',   'lon',[105.5 110],      'lat',[18 22]) );
addParameter(P,'rois_cfg', rois_cfg);

parse(P,varargin{:});
O = P.Results;

if ~exist(O.outdir,'dir'), mkdir(O.outdir); end
sty = nonmap_style();

seasons = struct('name',{'Winter','Spring','Summer','Autumn'}, ...
                 'months',{[12 1 2],[3 4 5],[6 7 8],[9 10 11]});

%% ---------------- 1) 装载缓存、裁剪、基本量 ----------------
[Lon,Lat,FP_mon,tmon] = load_cache_FP(O.cache_fp);
CHL_mon = load_cache_CHL(O.cache_chl, tmon);

[Lon,Lat,FP_mon,CHL_mon] = crop_all_to_bbox(Lon,Lat,FP_mon,CHL_mon,O.bbox);
landmask  = ~any(isfinite(FP_mon), 3);
cover_chl =  any(isfinite(CHL_mon),3);

rois      = define_rois_from_box(Lon,Lat,O.rois_cfg, cover_chl);
Wlat      = cosd(Lat); Wlat(~isfinite(Lat))=NaN;

[FP_year, yrs] = monthly_to_annual(FP_mon, tmon, 9);
[CHL_year,~]   = monthly_to_annual(CHL_mon,tmon, 9);

[FP_anom,  ~ ] = monthly_anomaly(FP_mon,  tmon, []);
[CHL_anom, ~ ] = monthly_anomaly(CHL_mon, tmon, []);
%% ---------------- 1b) 为 FP 气候态图准备“主导风向” ----------------
tmon01 = dateshift(tmon,'start','month');
[taux, tauy] = load_era5_uv_to_tau_monthly(O.era5_uv_daily_nc, Lon, Lat, tmon01);

% 基于 monsoon_box 计算各季节区域平均主导风向
S_MON = seasonal_dominant_wind_box(taux, tauy, Lon, Lat, tmon01, seasons, O.monsoon_box);
%% ---------------- 2) 四季气候态（FP/CHL） ----------------
S_FP  = seasonal_climatology(FP_mon,  tmon, seasons);
S_CHL = seasonal_climatology(CHL_mon, tmon, seasons);
for k=1:4, S_FP(k).mean(landmask)=NaN; end
for k=1:4, S_CHL(k).mean(~cover_chl)=NaN; end

plot_seasonal_panel_uniform_fp_wind(Lon,Lat,S_FP,S_MON, ...
   'FP climatology', fullfile(O.outdir,'01_FP_season_clim_wind'), ...
   struct('cmap',@() flipud(cmocean('ice')),'clims',[0 0.5], ...
          'cb_label','Front Probability','bbox',O.bbox));

plot_seasonal_panel_uniform(Lon,Lat,S_CHL, ...
   'CHL climatology', fullfile(O.outdir,'01_CHL_season_clim'), ...
   struct('cmap',@() turbo,'clims',[], ...
          'cb_label','CHL (mg m^{-3})','bbox',O.bbox));

%% ---------------- 3) 年度序列 + 趋势 + 星号（MK p） ----------------
plot_annual_series_with_sig(FP_year, yrs, Lat, rois, 'FP', ...
    fullfile(O.outdir,'02_FP_annual_series_sig'), sty, ...
    'broken_y', true, 'break_roi_idx', 2);

plot_annual_series_with_sig(CHL_year, yrs, Lat, rois, 'CHL', ...
    fullfile(O.outdir,'02_CHL_annual_series_sig'), sty);
%% ---------------- 3b) 年时间序列自相关分析（Domain + ROI） ----------------
plot_annual_autocorr_domain_roi(FP_year, yrs, Lat, rois, 'FP', ...
    fullfile(O.outdir,'02b_FP_annual_autocorr'), sty, ...
    'maxlag', 8);

plot_annual_autocorr_domain_roi(CHL_year, yrs, Lat, rois, 'CHL', ...
    fullfile(O.outdir,'02b_CHL_annual_autocorr'), sty, ...
    'maxlag', 8);

%% ---------------- 6) ERA5: τ -> w_E + Monsoon index（并做显著性） ------
tmon01 = dateshift(tmon,'start','month');

[taux, tauy] = load_era5_uv_to_tau_monthly(O.era5_uv_daily_nc, Lon, Lat, tmon01);
[wE, ~]      = ekman_pumping_from_tau(Lon, Lat, taux, tauy);
[wE_anom,~]  = monthly_anomaly(wE, tmon01, []);

% Monsoon index (tau projection NE↔SW) + monthly anomaly
mon = monsoon_index_from_tau(taux, tauy, Lon, Lat, tmon01, O.monsoon_box);
mon_anom = monthly_anom_1d(mon, tmon01);

%% ---------------- 7) 强/弱季风合成（winter, summer）ΔFP'/ΔCHL' + FDR --------
% 年平均的冬/夏季风强度 -> 强弱年掩膜
[maskW_str, maskW_weak] = strong_weak_season_masks(mon, tmon01, [12 1 2], O.monsoon_q);
[maskS_str, maskS_weak] = strong_weak_season_masks(mon, tmon01, [6 7 8],  O.monsoon_q);

% 对齐到 tmon（FP/CHL 的月异常时间轴）
[maskW_str_t, maskW_weak_t] = align_mask_by_ym(maskW_str, maskW_weak, tmon01, tmon);
[maskS_str_t, maskS_weak_t] = align_mask_by_ym(maskS_str, maskS_weak, tmon01, tmon);

% 只做 winter 与 summer 这两张
DJF = [12 1 2]; JJA = [6 7 8];

[DFP_W, pW_FP]   = composite_diff_with_p(FP_anom,  tmon, maskW_str_t, maskW_weak_t, DJF);
[DCHL_W, pW_CHL] = composite_diff_with_p(CHL_anom, tmon, maskW_str_t, maskW_weak_t, DJF);

sigW_FP  = fdr_bh_mask(pW_FP,  O.alpha_fdr);
sigW_CHL = fdr_bh_mask(pW_CHL, O.alpha_fdr);

[DFP_S, pS_FP]   = composite_diff_with_p(FP_anom,  tmon, maskS_str_t, maskS_weak_t, JJA);
[DCHL_S, pS_CHL] = composite_diff_with_p(CHL_anom, tmon, maskS_str_t, maskS_weak_t, JJA);

sigS_FP  = fdr_bh_mask(pS_FP,  O.alpha_fdr);
sigS_CHL = fdr_bh_mask(pS_CHL, O.alpha_fdr);

plot_2x2_diffmaps_with_sig(Lon,Lat, ...
    DFP_W, sigW_FP,  'ΔFP′ (Strong−Weak winter monsoon; DJF)', ...
    DCHL_W, sigW_CHL,'ΔCHL′ (Strong−Weak winter monsoon; DJF)', ...
    DFP_S, sigS_FP,  'ΔFP′ (Strong−Weak summer monsoon; JJA)', ...
    DCHL_S, sigS_CHL,'ΔCHL′ (Strong−Weak summer monsoon; JJA)', ...
    fullfile(O.outdir,'06_monsoon_strWeak_diff_FP_CHL_FDR'), O.bbox);

%% ---------------- 8) CMEMS：speed/MLD 异常 ----------------------
SPD_A = []; MLD_A = [];
if O.doCMEMS
    C = load_cmems_phys_to_target(O.cmems_dir, Lon, Lat, tmon, O.bbox);
    spd = hypot(C.u, C.v);
    [SPD_A,~] = monthly_anomaly(spd,   tmon, []);
    [MLD_A,~] = monthly_anomaly(C.mld, tmon, []);
end

%% ---------------- 9) 多元回归（ROI×季节）beta + 星号 -------------------
if ~isempty(SPD_A) && ~isempty(MLD_A)
    % 对齐 wE/mon 到 tmon（按 ym 交集）
    % ---- 把 wE / Monsoon 映射到 tmon（月-年对齐），确保所有变量同一时间轴 ----
    wE_t  = map_3d_by_ym(wE_anom,  tmon01, tmon);     % ny×nx×Nm (on tmon)
    mon_t = map_1d_by_ym(mon_anom, tmon01, tmon);     % Nm×1     (on tmon)

    % ---- 9) 多元回归（ROI×季节）beta + 星号（标准化 β） ----
    wE_res_t = orthogonalize_wE_against_mon(wE_t, mon_t, tmon, Lat, rois, seasons);

    multi_reg_roi_season_with_stars_v2(CHL_anom, FP_anom, SPD_A, MLD_A, wE_res_t, mon_t, ...
        tmon, Lat, rois, seasons, O.alpha_sig, fullfile(O.outdir,'07_multiReg_beta_sig_orthoWE'), sty);

    % ---- 9b) 两步回归/中介证据：β_mon before/after + β_FP（ROI×季节，1张图）----
    two_step_mediation_roi_season_fig(FP_anom, CHL_anom, SPD_A, MLD_A, wE_res_t, mon_t, ...
    tmon, Lat, rois, seasons, O.alpha_sig, fullfile(O.outdir,'07b_mediation_orthoWE'), sty);

    % ---- 9c) R² 对比 + ΔR²（加入 FP 后的增量）(ROI×季节，1张图) ----
    plot_deltaR2_roi_season(FP_anom, CHL_anom, SPD_A, MLD_A, wE_res_t, mon_t, ...
        tmon, Lat, rois, seasons, fullfile(O.outdir,'07c_R2_deltaR2_orthoWE'), sty);

end


%% ======================================================================
%                                STYLE
% ======================================================================
function sty = nonmap_style()
sty.font = 'Times New Roman';
sty.fs = 18; sty.fs_label=18; sty.fs_title=20; sty.fs_legend=14;
sty.lw = 2.2; sty.ms = 8; sty.alpha_pt = 0.35; sty.alpha_ci = 0.55;
sty.colors.roi    = [160 101 147; 0 165 155; 96 134 197; 31 76 123]/255;
sty.colors.season = [0 193 194; 71 175 121; 210 170 58; 106 93 196]/255;
sty.colors.fp     = [89 121 162]/255;
end

function apply_nonmap_style(ax, sty)
if nargin<1 || isempty(ax), ax = gca; end
if nargin<2 || isempty(sty), sty = nonmap_style(); end
set(ax,'FontName',sty.font,'FontSize',sty.fs,'TickDir','out','Box','on');
grid(ax,'on');
end

%% ======================================================================
%                          SIGNIFICANCE UTILS
% ======================================================================
function s = p2star(p)
% Classic stars: <0.001 ***, <0.01 **, <0.05 *, else ''
if ~isfinite(p), s=''; return; end
if p < 1e-3, s='***';
elseif p < 1e-2, s='**';
elseif p < 5e-2, s='*';
else, s='';
end
end

function sig = fdr_bh_mask(p, alpha)
% Benjamini–Hochberg FDR mask (true where significant)
sig = false(size(p));
v = p(isfinite(p));
if isempty(v), return; end
[ps, idx] = sort(v(:));
m = numel(ps);
thr = (1:m)'/m * alpha;
k = find(ps <= thr, 1, 'last');
if isempty(k), return; end
cut = ps(k);
sig = isfinite(p) & (p <= cut);
end

function WE_res = orthogonalize_wE_against_mon(WE, MON, tmon, Lat, rois, seasons)
% ROI×Season-wise: regress ROI-mean w_E on Mon, remove fitted part from maps within ROI.

tmon = tmon(:);
MON  = MON(:);

[ny,nx,nt] = size(WE);
assert(nt == numel(tmon), 'WE third dim must match numel(tmon).');
assert(numel(MON) == nt,  'MON must be aligned to tmon.');

WE_res = WE;

nR = numel(rois);
nS = numel(seasons);

for r = 1:nR
    mROI = rois(r).mask;
    if isempty(mROI) || nnz(mROI)==0, continue; end

    for s = 1:nS
        idxS = ismember(month(tmon), seasons(s).months);
        if nnz(idxS) < 12, continue; end

        % ROI-mean time series (length = sum(idxS))
        weS  = roi_series_aw(WE(:,:,idxS), Lat, mROI);
        weS  = weS(:);                 % <<< 关键：强制列向量
        monS = MON(idxS);
        monS = monS(:);                % <<< 关键：强制列向量

        % 防御性检查：避免隐式扩展产生 N×N
        if numel(weS) ~= numel(monS)
            warning('orthogonalize_wE: length mismatch (ROI %d, season %d): weS=%d, monS=%d. Skip.',...
                r, s, numel(weS), numel(monS));
            continue;
        end

        ok = isfinite(weS) & isfinite(monS);   % 这里必然是 N×1
        if nnz(ok) < 18
            continue;
        end

        % Fit: weS = a + b*monS + e   (only on ok samples)
        X = [ones(nnz(ok),1), monS(ok)];
        b = X \ weS(ok);   % [a; slope]

        % fitted component for ALL season months
        fitS = nan(numel(monS),1);
        okm = isfinite(monS);
        fitS(okm) = b(1) + b(2).*monS(okm);

        % subtract fitted component from each month-map within ROI
        tt = find(idxS);
        for k = 1:numel(tt)
            if ~isfinite(fitS(k)), continue; end
            A = WE_res(:,:,tt(k));
            A(mROI) = A(mROI) - fitS(k);
            WE_res(:,:,tt(k)) = A;
        end
    end
end
end

%% ======================================================================
%                                PLOTS
% ======================================================================
function plot_seasonal_panel_uniform(Lon,Lat,S,ttl,outpng,cfg)
if nargin < 6 || isempty(cfg), cfg = struct(); end
def.cmap=@() cmocean('balance'); def.clims=[]; def.cb_label=''; def.bbox=[];
cfg = merge_defaults(def,cfg);
if isempty(cfg.bbox)
    cfg.bbox = struct('lon',[min(Lon(:)) max(Lon(:))],'lat',[min(Lat(:)) max(Lat(:))]);
end

dat = cat(3, S.mean);
v = dat(isfinite(dat));
if isempty(cfg.clims)
    if isempty(v), clim_use=[0 1];
    else
        p = prctile(v,[2 98]); if diff(p)==0, p=[min(v) max(v)]; end
        clim_use = p;
    end
else
    clim_use = cfg.clims;
end

f=figure('Color','w','Position',[80 80 1200 880]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for k=1:4
    nexttile;
    m_proj('mercator','lon',cfg.bbox.lon,'lat',cfg.bbox.lat);
    m_pcolor(Lon,Lat,S(k).mean); shading flat
    m_gshhs_i('patch',[.85 .85 .85],'edgecolor','k','linewidth',0.5);
    m_grid('box','fancy','linestyle','none','fontsize',10);
    colormap(cfg.cmap()); caxis(clim_use);
    title(S(k).name,'FontName','Times New Roman','FontSize',16,'FontWeight','bold');
end

cb=colorbar('Location','southoutside'); cb.Box='on';
cb.Label.String = cfg.cb_label;
sgtitle(ttl,'FontName','Times New Roman','FontSize',18,'FontWeight','bold');

if ~isempty(outpng)
    saveas(f,[outpng '.png']); saveas(f,[outpng '.fig']);
end
end

function plot_annual_series_with_sig(Ystack, yrs, Lat, rois, tag, outbase, sty, varargin)

% ---- options ----
P = inputParser;
addParameter(P,'broken_y', false, @islogical);
addParameter(P,'break_roi_idx', 2, @isscalar);   % default: ROI-B
addParameter(P,'minN', 6, @isscalar);
parse(P,varargin{:});
opt = P.Results;

W = cosd(Lat);
dom = series_weighted_mean(Ystack, W, true(size(W)));
[sD, pD] = trend_ts_senslope_mk(dom(:), yrs(:));
yD = sD*yrs + (median(dom,'omitnan') - sD*median(yrs));

nR = numel(rois);
TS = nan(nR,numel(yrs)); SL=nan(nR,1); PV=nan(nR,1); YF=nan(nR,numel(yrs));

for r=1:nR
    ts = series_weighted_mean(Ystack, W, rois(r).mask);
    TS(r,:) = ts;
    [SL(r), PV(r)] = trend_ts_senslope_mk(ts(:), yrs(:));
    YF(r,:) = SL(r)*yrs + (median(ts,'omitnan') - SL(r)*median(yrs));
end

% ---------- normal plot ----------
if ~opt.broken_y
    f=figure('Color','w','Position',[80 70 1200 520]); hold on; box on; grid on;
    cDom = [0.33 0.26 0.43];
    plot(yrs, dom, '-o','Color',cDom,'LineWidth',sty.lw,'MarkerFaceColor',cDom,'MarkerSize',sty.ms);
    plot(yrs, yD,  '--','Color',cDom,'LineWidth',sty.lw);

    labels = cell(0,1); handles = gobjects(0,1);
    handles(end+1)=plot(nan,nan,'-o','Color',cDom,'LineWidth',sty.lw,'MarkerFaceColor',cDom,'MarkerSize',sty.ms);
    labels{end+1}=sprintf('Domain (%s)', tag);
    handles(end+1)=plot(nan,nan,'--','Color',cDom,'LineWidth',sty.lw);
    labels{end+1}=sprintf('Domain trend %s (p=%.3g)', p2star(pD), pD);

    for r=1:nR
        c = sty.colors.roi(r,:);
        plot(yrs, TS(r,:), '-o','Color',c,'LineWidth',sty.lw,'MarkerFaceColor',c,'MarkerSize',sty.ms);
        plot(yrs, YF(r,:), '--','Color',c,'LineWidth',sty.lw);

        handles(end+1)=plot(nan,nan,'-o','Color',c,'LineWidth',sty.lw,'MarkerFaceColor',c,'MarkerSize',sty.ms);
        labels{end+1}=rois(r).name;
        handles(end+1)=plot(nan,nan,'--','Color',c,'LineWidth',sty.lw);
        labels{end+1}=sprintf('%s trend %s (p=%.3g)', rois(r).name, p2star(PV(r)), PV(r));
    end

    xlabel('Year'); ylabel(tag);
    title(sprintf('%s annual series (solid) & Theil–Sen trend (dashed) with MK p-stars', tag));
    lgd=legend(handles, labels,'Location','eastoutside'); lgd.Box='off';
    apply_nonmap_style(gca, sty);

    if ~isempty(outbase)
        saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
    end
    return
end

% ---------- broken-y plot ----------
iB = opt.break_roi_idx;
iB = max(1,min(nR,iB));

others = [dom(:); reshape(TS(setdiff(1:nR,iB),:), [], 1)];
Bser   = TS(iB,:).';

minO = min(others,[],'omitnan');  maxO = max(others,[],'omitnan');
minB = min(Bser,[],'omitnan');    maxB = max(Bser,[],'omitnan');
allv = [others; Bser];
minA = min(allv,[],'omitnan');    maxA = max(allv,[],'omitnan');
rngA = maxA - minA; if ~isfinite(rngA) || rngA==0, rngA=1; end

% decide which group is lower/higher
medO = median(others,'omitnan');  medB = median(Bser,'omitnan');
B_is_low = (medB < medO);

padO = 0.06*(maxO-minO+eps);
padB = 0.06*(maxB-minB+eps);

if B_is_low
    ylim_bot = [minB-padB, maxB+padB];
    ylim_top = [minO-padO, maxO+padO];
else
    ylim_bot = [minO-padO, maxO+padO];
    ylim_top = [minB-padB, maxB+padB];
end

% build figure with two axes
f = figure('Color','w','Position',[80 70 1200 640]);

axTop = axes('Position',[0.08 0.55 0.70 0.36]); hold(axTop,'on'); box(axTop,'on'); grid(axTop,'on');
axBot = axes('Position',[0.08 0.12 0.70 0.36]); hold(axBot,'on'); box(axBot,'on'); grid(axBot,'on');

% plot lines on both axes (hide from legend to avoid duplicates)
plot_lines(axTop); ylim(axTop, ylim_top);
plot_lines(axBot); ylim(axBot, ylim_bot);

% cosmetics
set(axTop,'XTickLabel',[]);  % no x labels on top
xlabel(axBot,'Year'); ylabel(axBot, tag);
ylabel(axTop, tag);

title(axTop, sprintf('%s annual series with broken y-axis (ROI-%d highlighted)', tag, iB));

apply_nonmap_style(axTop, sty);
apply_nonmap_style(axBot, sty);

linkaxes([axTop axBot],'x');
xlim(axBot,[min(yrs) max(yrs)]);

% draw break marks //
add_break_marks(axTop,'bottom');
add_break_marks(axBot,'top');

% legend (dummy handles only once)
labels = cell(0,1); handles = gobjects(0,1);
cDom = [0.33 0.26 0.43];
handles(end+1)=plot(axBot,nan,nan,'-o','Color',cDom,'LineWidth',sty.lw,'MarkerFaceColor',cDom,'MarkerSize',sty.ms);
labels{end+1}=sprintf('Domain (%s)', tag);
handles(end+1)=plot(axBot,nan,nan,'--','Color',cDom,'LineWidth',sty.lw);
labels{end+1}=sprintf('Domain trend %s (p=%.3g)', p2star(pD), pD);

for r=1:nR
    c = sty.colors.roi(r,:);
    handles(end+1)=plot(axBot,nan,nan,'-o','Color',c,'LineWidth',sty.lw,'MarkerFaceColor',c,'MarkerSize',sty.ms);
    labels{end+1}=rois(r).name;
    handles(end+1)=plot(axBot,nan,nan,'--','Color',c,'LineWidth',sty.lw);
    labels{end+1}=sprintf('%s trend %s (p=%.3g)', rois(r).name, p2star(PV(r)), PV(r));
end

lgd = legend(axTop, handles, labels, 'Location','eastoutside'); lgd.Box='off';

if ~isempty(outbase)
    saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
end

% ===== nested helpers =====
    function plot_lines(ax)
        cDom2 = [0.33 0.26 0.43];
        plot(ax, yrs, dom, '-o','Color',cDom2,'LineWidth',sty.lw,'MarkerFaceColor',cDom2,'MarkerSize',sty.ms,'HandleVisibility','off');
        plot(ax, yrs, yD,  '--','Color',cDom2,'LineWidth',sty.lw,'HandleVisibility','off');

        for rr=1:nR
            cc = sty.colors.roi(rr,:);
            plot(ax, yrs, TS(rr,:), '-o','Color',cc,'LineWidth',sty.lw,'MarkerFaceColor',cc,'MarkerSize',sty.ms,'HandleVisibility','off');
            plot(ax, yrs, YF(rr,:), '--','Color',cc,'LineWidth',sty.lw,'HandleVisibility','off');
        end
    end

    function add_break_marks(ax, where)
        xl = xlim(ax); yl = ylim(ax);
        dx = 0.02*(xl(2)-xl(1));
        dy = 0.05*(yl(2)-yl(1));
        if strcmpi(where,'bottom')
            y0 = yl(1);
            % left //
            plot(ax,[xl(1)+dx xl(1)+2*dx],[y0+dy y0],'k-','LineWidth',1.5,'HandleVisibility','off');
            plot(ax,[xl(1)+2.3*dx xl(1)+3.3*dx],[y0+dy y0],'k-','LineWidth',1.5,'HandleVisibility','off');
            % right //
            plot(ax,[xl(2)-2*dx xl(2)-dx],[y0 y0+dy],'k-','LineWidth',1.5,'HandleVisibility','off');
            plot(ax,[xl(2)-3.3*dx xl(2)-2.3*dx],[y0 y0+dy],'k-','LineWidth',1.5,'HandleVisibility','off');
        else
            y0 = yl(2);
            % left //
            plot(ax,[xl(1)+dx xl(1)+2*dx],[y0 y0-dy],'k-','LineWidth',1.5,'HandleVisibility','off');
            plot(ax,[xl(1)+2.3*dx xl(1)+3.3*dx],[y0 y0-dy],'k-','LineWidth',1.5,'HandleVisibility','off');
            % right //
            plot(ax,[xl(2)-2*dx xl(2)-dx],[y0-dy y0],'k-','LineWidth',1.5,'HandleVisibility','off');
            plot(ax,[xl(2)-3.3*dx xl(2)-2.3*dx],[y0-dy y0],'k-','LineWidth',1.5,'HandleVisibility','off');
        end
    end
end

function plot_2x2_diffmaps_with_sig(Lon,Lat,A,sA,ttlA,B,sB,ttlB,C,sC,ttlC,D,sD,ttlD,outbase,bbox)
f=figure('Color','w','Position',[80 80 1250 900]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

P = {A,sA,ttlA; B,sB,ttlB; C,sC,ttlC; D,sD,ttlD};
for i=1:4
    nexttile;
    m_proj('mercator','lon',bbox.lon,'lat',bbox.lat);
    Z = P{i,1}; sig = P{i,2}; ttl=P{i,3};
    m_pcolor(Lon,Lat,Z); shading flat; hold on;
    m_gshhs_i('patch',[.85 .85 .85],'edgecolor','k','linewidth',0.5);
    m_grid('box','fancy','linestyle','none','fontsize',10);
    colormap(cmocean('balance'));
    % symmetric clims
    v=Z(isfinite(Z)); if isempty(v), caxis([-1 1]); else, vmax=prctile(abs(v),98); if vmax==0, vmax=1; end; caxis([-vmax vmax]); end
    title(ttl,'FontName','Times New Roman','FontSize',14,'FontWeight','bold');

    if ~isempty(sig)
        step=2;
        Ms = sig & isfinite(Z);
        [iy,ix]=find(Ms); sel=1:step:numel(iy); iy=iy(sel); ix=ix(sel);
        m_plot(Lon(sub2ind(size(Lon),iy,ix)), Lat(sub2ind(size(Lat),iy,ix)), 'k.','MarkerSize',6);
    end
end
cb=colorbar('Location','southoutside'); cb.Box='on'; cb.Label.String='Difference (Strong−Weak)';
sgtitle('Strong−Weak monsoon composites (with FDR stippling)','FontName','Times New Roman','FontSize',18,'FontWeight','bold');

if ~isempty(outbase)
    saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
end
end

%% ======================================================================
%                       REGRESSION (beta + stars)
% ======================================================================
function X_tgt = map_3d_by_ym(X_src, t_src, t_tgt)
% Map ny×nx×Nt_src -> ny×nx×Nt_tgt by matching year-month, fill NaN for missing
t_src=t_src(:); t_tgt=t_tgt(:);
[ny,nx,~]=size(X_src);
X_tgt = nan(ny,nx,numel(t_tgt),'like',X_src);

ym_src = year(t_src)*100 + month(t_src);
ym_tgt = year(t_tgt)*100 + month(t_tgt);
[~,ia,ib] = intersect(ym_src, ym_tgt);

if ~isempty(ia)
    X_tgt(:,:,ib) = X_src(:,:,ia);
end
end

function multi_reg_roi_season_with_stars_v2(CHL_a, FP_a, SPD_a, MLD_a, WE_a, MON_a, ...
    tmon, Lat, rois, seasons, alpha_sig, outbase, sty)
% Standardized multiple regression per ROI×season:
% CHL′ ~ FP′ + speed′ + MLD′ + w_E′ + Mon′   (β + p-stars)
tmon=tmon(:); MON_a=MON_a(:);
nR=numel(rois); nS=numel(seasons);
predNames = {'FP','speed','MLD','w_E','Mon'};

B  = nan(nR,nS,5);
PV = nan(nR,nS,5);
N  = nan(nR,nS);
VIF_all  = nan(nR,nS,5);
COND_all = nan(nR,nS);
R2j_all  = nan(nR,nS,5); % 可选：存每个VIF对应的R2j

for r=1:nR
    y_all   = roi_series_aw(CHL_a, Lat, rois(r).mask);
    fp_all  = roi_series_aw(FP_a,  Lat, rois(r).mask);
    spd_all = roi_series_aw(SPD_a, Lat, rois(r).mask);
    mld_all = roi_series_aw(MLD_a, Lat, rois(r).mask);
    we_all  = roi_series_aw(WE_a,  Lat, rois(r).mask);
    mon_all = MON_a;

    for s=1:nS
        idxS = ismember(month(tmon), seasons(s).months);

        y = y_all(idxS);
        X = [fp_all(idxS), spd_all(idxS), mld_all(idxS), we_all(idxS), mon_all(idxS)];
        ok = all(isfinite([y,X]),2);
        y=y(ok); X=X(ok,:);
        N(r,s)=numel(y);
        if numel(y) < 18, continue; end

        [Zy, oky] = zscore_safe(y);
        [ZX, okx] = zscore_safe(X);
        if ~oky || ~okx, continue; end

        % ---- VIF / collinearity diagnostics ----
        [VIF, R2j, kappa] = vif_from_X(ZX);
        VIF_all(r,s,:)  = VIF;
        R2j_all(r,s,:)  = R2j;
        COND_all(r,s)   = kappa;

        % 可选：如果你想在命令行提示高共线性
        if max(VIF) > 10
            fprintf('[VIF warn] %s | %s : max VIF = %.2f, cond = %.1f\n', ...
                rois(r).name, seasons(s).name, max(VIF), kappa);
        end

        % ---- regression ----
        mdl = fitlm(ZX, Zy, 'Intercept', true);
        B(r,s,:)  = mdl.Coefficients.Estimate(2:end);
        PV(r,s,:) = mdl.Coefficients.pValue(2:end);
    end
end

% ---- plot beta with stars (ROI panels) ----
f=figure('Color','w','Position',[90 70 1250 820]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

for r=1:nR
    nexttile; hold on; box on; grid on;
    Br = squeeze(B(r,:,:));    % nS×5
    PVr= squeeze(PV(r,:,:));   % nS×5
    if ~any(isfinite(Br(:)))
        text(0.1,0.5,'No valid regression (NaNs / N too small)','Units','normalized');
        title(rois(r).name); apply_nonmap_style(gca,sty); continue
    end

    bh=bar(Br,'grouped');
    set(gca,'XTick',1:nS,'XTickLabel',{seasons.name});
    ylabel('Standardized \beta'); ylim([-1 1]); yline(0,'k-');
    title(sprintf('%s', rois(r).name));

    for ip=1:5
        x = bh(ip).XEndPoints; yb = bh(ip).YEndPoints;
        for s=1:nS
            st = p2star(PVr(s,ip));
            if ~isempty(st) && isfinite(yb(s))
                text(x(s), yb(s)+0.06*sign(yb(s)+eps), st, ...
                    'HorizontalAlignment','center','FontSize',16,'FontWeight','bold');
            end
        end
    end

    legend(predNames,'Location','best','Box','off');
    apply_nonmap_style(gca, sty);
end

sgtitle('ROI×Season regression: CHL′ ~ FP′ + speed′ + MLD′ + w_E′ + Mon′ (standardized \beta; stars from p)','FontWeight','bold');

if ~isempty(outbase)
    saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
    save([outbase '_diag.mat'], ...
    'B','PV','N','predNames', ...
    'VIF_all','R2j_all','COND_all');

end
% ---- plot VIF heatmaps ----
f2 = figure('Color','w','Position',[120 80 1250 820]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
for r=1:nR
    nexttile;
    V = squeeze(VIF_all(r,:,:)); % nS×5
    imagesc(V); axis tight; colorbar;
    set(gca,'XTick',1:5,'XTickLabel',predNames, ...
        'YTick',1:nS,'YTickLabel',{seasons.name});
    title([rois(r).name ' VIF (Season×Predictor)']);
end
saveas(f2,[outbase '_VIF.png']);
saveas(f2,[outbase '_VIF.fig']);

end

function two_step_mediation_roi_season_fig(FP_a, CHL_a, SPD_a, MLD_a, WE_a, MON_a, ...
    tmon, Lat, rois, seasons, alpha_sig, outbase, sty)
% Mediation-style evidence (ROI×Season):
%  (before) CHL′ ~ Mon′ + speed′ + MLD′ + w_E′
%  (after ) CHL′ ~ FP′ + Mon′ + speed′ + MLD′ + w_E′
% Plot: beta_mon_before vs beta_mon_after + beta_FP_after, with p-stars

tmon=tmon(:); MON_a=MON_a(:);
nR=numel(rois); nS=numel(seasons);

b_mon_before = nan(nR,nS); p_mon_before = nan(nR,nS);
b_mon_after  = nan(nR,nS); p_mon_after  = nan(nR,nS);
b_fp_after   = nan(nR,nS); p_fp_after   = nan(nR,nS);

for r=1:nR
    chl = roi_series_aw(CHL_a, Lat, rois(r).mask);
    fp  = roi_series_aw(FP_a,  Lat, rois(r).mask);
    spd = roi_series_aw(SPD_a, Lat, rois(r).mask);
    mld = roi_series_aw(MLD_a, Lat, rois(r).mask);
    we  = roi_series_aw(WE_a,  Lat, rois(r).mask);
    mon = MON_a;

    for s=1:nS
        idxS = ismember(month(tmon), seasons(s).months);

        y  = chl(idxS);
        Xc = [mon(idxS), spd(idxS), mld(idxS), we(idxS)];              % controls (Mon first)
        Xf = [fp(idxS),  mon(idxS), spd(idxS), mld(idxS), we(idxS)];  % full (FP first, Mon second)

        ok = all(isfinite([y,Xc]),2);  y1=y(ok); Xc1=Xc(ok,:);
        if numel(y1) >= 18
            [Zy,oky]=zscore_safe(y1);
            [ZX,okx]=zscore_safe(Xc1);
            if oky && okx
                mdl = fitlm(ZX,Zy,'Intercept',true);
                b_mon_before(r,s) = mdl.Coefficients.Estimate(2);  % Mon is 1st
                p_mon_before(r,s) = mdl.Coefficients.pValue(2);
            end
        end

        ok = all(isfinite([y,Xf]),2);  y2=y(ok); Xf2=Xf(ok,:);
        if numel(y2) >= 18
            [Zy,oky]=zscore_safe(y2);
            [ZX,okx]=zscore_safe(Xf2);
            if oky && okx
                mdl = fitlm(ZX,Zy,'Intercept',true);
                b_fp_after(r,s)   = mdl.Coefficients.Estimate(2);  % FP is 1st
                p_fp_after(r,s)   = mdl.Coefficients.pValue(2);
                b_mon_after(r,s)  = mdl.Coefficients.Estimate(3);  % Mon is 2nd
                p_mon_after(r,s)  = mdl.Coefficients.pValue(3);
            end
        end
    end
end

% ---- plot (1 figure, ROI panels) ----
f=figure('Color','w','Position',[90 70 1250 820]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

seriesNames = {'\beta_{Mon} (before)','\beta_{Mon} (after +FP)','\beta_{FP} (after)'};

for r=1:nR
    nexttile; hold on; box on; grid on;

    Br = [b_mon_before(r,:).', b_mon_after(r,:).', b_fp_after(r,:).']; % nS×3
    bh = bar(Br,'grouped');
    set(gca,'XTick',1:nS,'XTickLabel',{seasons.name});
    ylabel('Standardized \beta'); ylim([-1 1]); yline(0,'k-');
    title(sprintf('%s', rois(r).name));

    % stars
    PVr = [p_mon_before(r,:).', p_mon_after(r,:).', p_fp_after(r,:).']; % nS×3
    for j=1:3
        x = bh(j).XEndPoints; yb = bh(j).YEndPoints;
        for s=1:nS
            st = p2star(PVr(s,j));
            if ~isempty(st) && isfinite(yb(s))
                text(x(s), yb(s)+0.06*sign(yb(s)+eps), st, ...
                    'HorizontalAlignment','center','FontSize',16,'FontWeight','bold');
            end
        end
    end

    legend(seriesNames,'Location','best','Box','off');
    apply_nonmap_style(gca, sty);
end

sgtitle('Mediation-style evidence (ROI×Season): Monsoon → FP → CHL (compare \beta_{Mon} before/after adding FP, and \beta_{FP})','FontWeight','bold');

if ~isempty(outbase)
    saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
    save([outbase '_diag.mat'], ...
        'b_mon_before','p_mon_before','b_mon_after','p_mon_after','b_fp_after','p_fp_after','seriesNames');
end
end

function plot_deltaR2_roi_season(FP_a, CHL_a, SPD_a, MLD_a, WE_a, MON_a, ...
    tmon, Lat, rois, seasons, outbase, sty)
% R² compare + ΔR² (increment when adding FP):
%  Reduced: CHL′ ~ Mon′ + speed′ + MLD′ + w_E′
%  Full   : CHL′ ~ FP′ + Mon′ + speed′ + MLD′ + w_E′
%  ΔR² = R²_full - R²_reduced
%  Also compute nested-model F-test p for ΔR² (since only 1 added predictor)

tmon=tmon(:); MON_a=MON_a(:);
nR=numel(rois); nS=numel(seasons);

R2_red  = nan(nR,nS);
R2_full = nan(nR,nS);
dR2     = nan(nR,nS);
p_dR2   = nan(nR,nS);

for r=1:nR
    chl = roi_series_aw(CHL_a, Lat, rois(r).mask);
    fp  = roi_series_aw(FP_a,  Lat, rois(r).mask);
    spd = roi_series_aw(SPD_a, Lat, rois(r).mask);
    mld = roi_series_aw(MLD_a, Lat, rois(r).mask);
    we  = roi_series_aw(WE_a,  Lat, rois(r).mask);
    mon = MON_a;

    for s=1:nS
        idxS = ismember(month(tmon), seasons(s).months);

        y  = chl(idxS);
        Xr = [mon(idxS), spd(idxS), mld(idxS), we(idxS)];
        Xf = [fp(idxS),  mon(idxS), spd(idxS), mld(idxS), we(idxS)];

        okr = all(isfinite([y,Xr]),2); y1=y(okr); Xr1=Xr(okr,:);
        okf = all(isfinite([y,Xf]),2); y2=y(okf); Xf2=Xf(okf,:);

        if numel(y1) < 18 || numel(y2) < 18, continue; end

        % standardize (R² invariant to scaling, but keep consistent)
        [Zy1,oky]=zscore_safe(y1); [ZXr,okx]=zscore_safe(Xr1);
        if ~(oky&&okx), continue; end
        mdlR = fitlm(ZXr, Zy1, 'Intercept', true);

        [Zy2,oky]=zscore_safe(y2); [ZXf,okx]=zscore_safe(Xf2);
        if ~(oky&&okx), continue; end
        mdlF = fitlm(ZXf, Zy2, 'Intercept', true);

        R2_red(r,s)  = mdlR.Rsquared.Ordinary;
        R2_full(r,s) = mdlF.Rsquared.Ordinary;
        dR2(r,s)     = R2_full(r,s) - R2_red(r,s);

        % nested-model F-test for added FP (df1=1)
        SSEr = mdlR.SSE; SSEf = mdlF.SSE;
        df1 = mdlR.DFE - mdlF.DFE;
        df2 = mdlF.DFE;
        if df1<=0 || df2<=0 || SSEr < SSEf
            p_dR2(r,s) = NaN;
        else
            F = ((SSEr - SSEf)/df1) / (SSEf/df2);
            p_dR2(r,s) = 1 - fcdf(F, df1, df2);
        end
    end
end

% ---- plot (ROI panels) ----
f=figure('Color','w','Position',[90 70 1250 820]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

seriesNames = {'R^2 reduced (no FP)','R^2 full (+FP)','\Delta R^2 (FP added)'};

for r=1:nR
    nexttile; hold on; box on; grid on;

    Br = [R2_red(r,:).', R2_full(r,:).', dR2(r,:).']; % nS×3
    bh = bar(Br,'grouped');
    set(gca,'XTick',1:nS,'XTickLabel',{seasons.name});
    ylabel('R^2 / \Delta R^2'); ylim([0 1]); yline(0,'k-');
    title(sprintf('%s', rois(r).name));

    % stars only for ΔR² (nested test)
    for s=1:nS
        st = p2star(p_dR2(r,s));
        if ~isempty(st) && isfinite(Br(s,3))
            x = bh(3).XEndPoints(s);
            yb = bh(3).YEndPoints(s);
            text(x, min(1, yb+0.06), st, 'HorizontalAlignment','center','FontSize',16,'FontWeight','bold');
        end
    end

    legend(seriesNames,'Location','best','Box','off');
    apply_nonmap_style(gca, sty);
end

sgtitle('R^2 comparison and \Delta R^2 when adding FP (ROI×Season; stars from nested F-test)','FontWeight','bold');

if ~isempty(outbase)
    saveas(f,[outbase '.png']); saveas(f,[outbase '.fig']);
    save([outbase '_diag.mat'],'R2_red','R2_full','dR2','p_dR2','seriesNames');
end
end

%% ======================================================================
%                               DATA UTILS
% ======================================================================
function [Lon,Lat,FP_mon,tmon] = load_cache_FP(cache_fp)
if ~isfile(cache_fp)
    error(['未找到 ',cache_fp,'；需要包含 Lon,Lat,FP_mon,tmon']);
end
S=load(cache_fp);
req={'Lon','Lat','FP_mon','tmon'};
for k=1:numel(req), assert(isfield(S,req{k}),['缺少字段: ',req{k}]); end
Lon=S.Lon; Lat=S.Lat; FP_mon=S.FP_mon; tmon=S.tmon(:);
end

function CHL_mon = load_cache_CHL(cache_chl, tmon_ref)
if ~isfile(cache_chl)
    error(['未找到 ',cache_chl,'；需要包含 CHL_mon,tmon']);
end
S=load(cache_chl);
assert(isfield(S,'CHL_mon')&&isfield(S,'tmon'),'CHL 缓存需含 CHL_mon,tmon');
CHL_all=S.CHL_mon; t_all=S.tmon(:); t_ref=tmon_ref(:);

[ny,nx,~]=size(CHL_all);
CHL_mon = nan(ny,nx,numel(t_ref),'like',CHL_all);
[tf,loc]=ismember(t_ref,t_all);
if any(~tf)
    warning('CHL 与 FP 时间不完全一致：缺失 %d/%d 个月，已填 NaN 对齐。', nnz(~tf), numel(tf));
end
CHL_mon(:,:,tf)=CHL_all(:,:,loc(tf));
end

function [Lon2,Lat2,FP2,CHL2] = crop_all_to_bbox(Lon,Lat,FP,CHL,bbox)
in = (Lon >= bbox.lon(1) & Lon <= bbox.lon(2) & ...
      Lat >= bbox.lat(1) & Lat <= bbox.lat(2));
rowKeep = any(in,2); colKeep = any(in,1);
Lon2 = Lon(rowKeep,colKeep);
Lat2 = Lat(rowKeep,colKeep);
FP2  = FP(rowKeep,colKeep,:);
CHL2 = CHL(rowKeep,colKeep,:);
end

function rois = define_rois_from_box(Lon,Lat,rcfg,cover_mask)
if nargin<4 || isempty(cover_mask), cover_mask=true(size(Lon)); end
names=fieldnames(rcfg);
rois=struct('name',{},'mask',{});
for i=1:numel(names)
    r=rcfg.(names{i});
    mask = Lon>=r.lon(1) & Lon<=r.lon(2) & Lat>=r.lat(1) & Lat<=r.lat(2);
    mask = mask & cover_mask;
    rois(end+1).name = r.name; %#ok<AGROW>
    rois(end).mask   = mask;
end
end

function [Ystack, yrs] = monthly_to_annual(Xmon, tmon, min_mon)
Y=year(tmon); yrs=unique(Y);
[ny,nx,~]=size(Xmon); Ystack=nan(ny,nx,numel(yrs));
for k=1:numel(yrs)
    idx=(Y==yrs(k));
    if nnz(idx)>=min_mon
        Ystack(:,:,k)=mean(Xmon(:,:,idx),3,'omitnan');
    end
end
end

function [Xanom, monClim] = monthly_anomaly(Xmon, tmon, base_years)
if isempty(base_years), mask_base=true(size(tmon));
else, mask_base=ismember(year(tmon), base_years(1):base_years(2));
end
Xanom=Xmon; monClim=cell(12,1);
for m=1:12
    idxm=(month(tmon)==m)&mask_base;
    monClim{m}=mean(Xmon(:,:,idxm),3,'omitnan');
    idx_all=(month(tmon)==m);
    Xanom(:,:,idx_all)=Xmon(:,:,idx_all)-monClim{m};
end
end

function S = seasonal_climatology(Xmon, tmon, seasons)
S=struct('name',{seasons.name},'mean',[]);
for s=1:numel(seasons)
    idx=ismember(month(tmon),seasons(s).months);
    S(s).mean=mean(Xmon(:,:,idx),3,'omitnan');
end
end

function v = roi_series_aw(Xstack, Lat, mask)
W = cosd(Lat); W(~mask)=NaN;
nt=size(Xstack,3); v=nan(nt,1);
for t=1:nt
    A=Xstack(:,:,t);
    w=W; w(~isfinite(A))=NaN;
    v(t)=nansum(nansum(A.*w))/nansum(nansum(w));
end
v=v(:);
end

function y = series_weighted_mean(Ystack, W, mask)
[~,~,nt]=size(Ystack); y=nan(1,nt);
WW=W; WW(~mask)=NaN;
for t=1:nt
    A=Ystack(:,:,t);
    w=WW; w(~isfinite(A))=NaN;
    y(t)=nansum(nansum(A.*w))/nansum(nansum(w));
end
end

function s = merge_defaults(def, user)
s=def; if ~isstruct(user), return; end
fn=fieldnames(user);
for i=1:numel(fn), s.(fn{i})=user.(fn{i}); end
end

%% ======================================================================
%                       TREND: Sen slope + MK p
% ======================================================================
function [slope, p] = trend_ts_senslope_mk(y, t)
y=y(:); t=t(:);
ok=isfinite(y)&isfinite(t);
y=y(ok); t=t(ok);
if numel(y)<6, slope=NaN; p=NaN; return; end
slope = sen_slope(y,t);
p = mann_kendall_p(y);
end

function b = sen_slope(y, t)
n=numel(y);
[Ti,Tj]=ndgrid(t,t);
[Yi,Yj]=ndgrid(y,y);
M=triu(true(n),1);
S=(Yj-Yi)./(Tj-Ti);
b=median(S(M),'omitnan');
end

function p = mann_kendall_p(x)
x=x(:); x=x(isfinite(x));
n=numel(x);
if n<6, p=NaN; return; end
S=0;
for i=1:n-1
    S = S + sum(sign(x(i+1:end)-x(i)));
end
% tie correction
ux=unique(x);
tp=0;
for k=1:numel(ux)
    tk=sum(x==ux(k));
    if tk>1
        tp = tp + tk*(tk-1)*(2*tk+5);
    end
end
VarS = (n*(n-1)*(2*n+5) - tp)/18;
if VarS<=0, p=NaN; return; end
if S>0, Z=(S-1)/sqrt(VarS);
elseif S<0, Z=(S+1)/sqrt(VarS);
else, Z=0;
end
p = 2*(1-normcdf(abs(Z),0,1));
end

%% ======================================================================
%                    COMPOSITE: Strong - Weak + Welch p
% ======================================================================
function [D, p] = composite_diff_with_p(Xanom, tmon, maskStrong, maskWeak, monthsSel)
tmon=tmon(:);
idxS = maskStrong(:) & ismember(month(tmon), monthsSel);
idxW = maskWeak(:)   & ismember(month(tmon), monthsSel);

A = Xanom(:,:,idxS);
B = Xanom(:,:,idxW);

D = mean(A,3,'omitnan') - mean(B,3,'omitnan');
p = welch_ttest_nan(A,B, 2, 2); % minN=2 each group
end

function p = welch_ttest_nan(A,B,minN1,minN2)
% A,B: ny×nx×nt  -> p: ny×nx
n1 = sum(isfinite(A),3);
n2 = sum(isfinite(B),3);
m1 = mean(A,3,'omitnan');
m2 = mean(B,3,'omitnan');
v1 = var(A,0,3,'omitnan');
v2 = var(B,0,3,'omitnan');

se = sqrt(v1./max(n1,1) + v2./max(n2,1));
t  = (m1-m2)./se;

df = (v1./max(n1,1) + v2./max(n2,1)).^2 ./ ...
     ( (v1.^2)./(max(n1,1).^2 .* max(n1-1,1)) + (v2.^2)./(max(n2,1).^2 .* max(n2-1,1)) );

p = 2*tcdf(-abs(t), df);

bad = (n1<minN1) | (n2<minN2) | ~isfinite(p) | ~isfinite(se) | (se<=0) | ~isfinite(df);
p(bad)=NaN;
end

function x = DummySafe(x), end %#ok<DEFNU>

%% ======================================================================
%                         MONSOON / TIME ALIGN
% ======================================================================
function mon = monsoon_index_from_tau(taux, tauy, Lon, Lat, tmon01, box)
mask = Lon>=box.lon(1) & Lon<=box.lon(2) & Lat>=box.lat(1) & Lat<=box.lat(2);
W = cosd(Lat); W(~mask)=NaN;
nt=size(taux,3);
mon=nan(nt,1);
for k=1:nt
    tx=taux(:,:,k); ty=tauy(:,:,k);
    proj=(tx+ty)/sqrt(2);
    w=W; w(~isfinite(proj))=NaN;
    mon(k)=nansum(nansum(proj.*w))/nansum(nansum(w));
end
mon=(mon-mean(mon,'omitnan'))./std(mon,[],'omitnan');
mon=mon(:);
end

function monA = monthly_anom_1d(x, t)
x=x(:); t=t(:);
monA=x;
for m=1:12
    idx=(month(t)==m) & isfinite(x);
    mu=mean(x(idx),'omitnan');
    monA(month(t)==m)=x(month(t)==m)-mu;
end
monA=(monA-mean(monA,'omitnan'))./std(monA,[],'omitnan');
end

function [maskStrong, maskWeak] = strong_weak_season_masks(mon, tmon01, months_season, qPair)
mon=mon(:); tmon01=tmon01(:);
Y=year(tmon01); M=month(tmon01);
% DJF cross-year: move Dec to next year
if any(months_season==12) && any(ismember(months_season,[1 2]))
    Y(M==12)=Y(M==12)+1;
end
yrs=unique(Y);
mon_seas=nan(numel(yrs),1);
for i=1:numel(yrs)
    idx=(Y==yrs(i)) & ismember(M,months_season) & isfinite(mon);
    if nnz(idx)>=2
        mon_seas(i)=mean(mon(idx),'omitnan');
    end
end
valid=isfinite(mon_seas);
maskStrong=false(size(mon));
maskWeak=false(size(mon));
if nnz(valid)<4, return; end
qLo=prctile(mon_seas(valid), qPair(1));
qHi=prctile(mon_seas(valid), qPair(2));
isStrong = mon_seas>=qHi;
isWeak   = mon_seas<=qLo;
for i=1:numel(yrs)
    idx=(Y==yrs(i)) & ismember(M,months_season);
    if isStrong(i), maskStrong(idx)=true; end
    if isWeak(i),   maskWeak(idx)=true;   end
end
end

function [maskStrong_t, maskWeak_t] = align_mask_by_ym(maskStrong, maskWeak, t_src, t_tgt)
maskStrong=logical(maskStrong(:)); maskWeak=logical(maskWeak(:));
t_src=t_src(:); t_tgt=t_tgt(:);
ym_src=year(t_src)*100+month(t_src);
ym_tgt=year(t_tgt)*100+month(t_tgt);
[~,ia,ib]=intersect(ym_src, ym_tgt);
maskStrong_t=false(numel(t_tgt),1);
maskWeak_t=false(numel(t_tgt),1);
maskStrong_t(ib)=maskStrong(ia);
maskWeak_t(ib)=maskWeak(ia);
end

function mon_t = map_1d_by_ym(x, tx, ty)
x=x(:); tx=tx(:); ty=ty(:);
ymx=year(tx)*100+month(tx);
ymy=year(ty)*100+month(ty);
[~,ia,ib]=intersect(ymx,ymy);
mon_t=nan(numel(ty),1);
mon_t(ib)=x(ia);
end

%% ======================================================================
%                      ERA5: daily u/v -> tau monthly
% ======================================================================
function [taux_mon, tauy_mon] = load_era5_uv_to_tau_monthly(nc_uv, Lon, Lat, t_target)
t_target=t_target(:);

lon_e = double(try_read(nc_uv, {'lon','longitude','x'}));
lat_e = double(try_read(nc_uv, {'lat','latitude','y'}));
time  = double(try_read(nc_uv, {'time'}));
tunits = ncreadatt(nc_uv,'time','units');
t_daily = cf_time_to_datetime(time, tunits);

U = double(try_read(nc_uv, {'u10','u','u10m','u_10m'}));
V = double(try_read(nc_uv, {'v10','v','v10m','v_10m'}));

if size(U,1) ~= numel(lat_e) && size(U,2) == numel(lat_e)
    U=permute(U,[2,1,3]); V=permute(V,[2,1,3]);
end

rho_air=1.225;
[nlat,nlon,nday]=size(U);
taux_d=nan(nlat,nlon,nday,'single');
tauy_d=nan(nlat,nlon,nday,'single');
for k=1:nday
    u=U(:,:,k); v=V(:,:,k);
    spd=hypot(u,v);
    Cd=drag_coeff_large_pond(spd);
    taux_d(:,:,k)=single(rho_air.*Cd.*spd.*u);
    tauy_d(:,:,k)=single(rho_air.*Cd.*spd.*v);
end

t_month=dateshift(t_daily,'start','month');
um=unique(t_month); nmon=numel(um);
taux_m=nan(nlat,nlon,nmon,'single');
tauy_m=nan(nlat,nlon,nmon,'single');
for i=1:nmon
    idx=(t_month==um(i));
    taux_m(:,:,i)=mean(taux_d(:,:,idx),3,'omitnan');
    tauy_m(:,:,i)=mean(tauy_d(:,:,idx),3,'omitnan');
end

[LonE,LatE]=meshgrid(lon_e,lat_e);
[ny,nx]=size(Lon);
taux_mon=nan(ny,nx,numel(t_target),'single');
tauy_mon=taux_mon;

[~,ia,ib]=intersect(um(:), t_target(:));
if isempty(ia), error('ERA5 与 tmon 无重叠月份。'); end
for k=1:numel(ia)
    tx=double(taux_m(:,:,ia(k)));
    ty=double(tauy_m(:,:,ia(k)));
    taux_mon(:,:,ib(k))=single(interp2(LonE,LatE,tx,Lon,Lat,'linear'));
    tauy_mon(:,:,ib(k))=single(interp2(LonE,LatE,ty,Lon,Lat,'linear'));
end
end

function V = try_read(ncfile, candidates)
V=[];
for i=1:numel(candidates)
    try
        V=ncread(ncfile,candidates{i});
        if ~isempty(V), return; end
    catch
    end
end
error('读取 %s 失败（变量名尝试：%s）。', ncfile, strjoin(candidates,', '));
end

function Cd = drag_coeff_large_pond(U10)
Cd = 1.2e-3 * ones(size(U10));
m1 = U10 >= 11 & U10 <= 25;
Cd(m1) = (0.49 + 0.065*U10(m1))*1e-3;
Cd(U10 > 25) = 2.0e-3;
end

function dt = cf_time_to_datetime(t, units)
u = strtrim(lower(string(units)));
u = regexprep(u, '\s*(utc|gmt|z)$', '');
tokens = regexp(u, '^(hours|hour|h|days|day|d)\s+since\s+([0-9]{4})-([0-9]{1,2})-([0-9]{1,2})(?:[ t]([0-9]{1,2}):([0-9]{1,2}):([0-9]{1,2}(?:\.[0-9]+)?))?$', 'tokens','once');
if isempty(tokens), error('无法解析 time units: %s', units); end
unit=tokens{1};
Y=str2double(tokens{2}); M=str2double(tokens{3}); D=str2double(tokens{4});
if numel(tokens)>=7 && ~isempty(tokens{7})
    hh=str2double(tokens{5}); mm=str2double(tokens{6}); ss=str2double(tokens{7});
else, hh=0; mm=0; ss=0;
end
base=datetime(Y,M,D,hh,mm,ss);
t=double(t(:));
if any(strcmp(unit,{'hours','hour','h'})), dt=base+hours(t);
else, dt=base+days(t);
end
dt = dateshift(dt,'start','month'); % monthly
end

%% ======================================================================
%                          EKMAN PUMPING
% ======================================================================
function [wE, curlTau] = ekman_pumping_from_tau(Lon,Lat,taux,tauy)
R=6371000; rho=1025; Omega=7.2921e-5;
phi=deg2rad(Lat); lam=deg2rad(Lon);
f=2*Omega*sin(phi);

[ny,nx,nt]=size(taux);
dlam=[diff(lam,1,2), lam(:,end)-lam(:,end-1)];
dphi=[diff(phi,1,1); phi(end,:)-phi(end-1,:)];
dx=R*cos(phi).*dlam;
dy=R*dphi;

curlTau=nan(ny,nx,nt,'single');
wE=nan(ny,nx,nt,'single');

badf = abs(f) < 1e-5;
for t=1:nt
    tx=double(taux(:,:,t)); ty=double(tauy(:,:,t));
    dtydx=[diff(ty,1,2)./dx(:,1:end-1), diff(ty(:,end-1:end),1,2)./dx(:,end)];
    dtxdy=[diff(tx,1,1)./dy(1:end-1,:); diff(tx(end-1:end,:),1,1)./dy(end,:)];
    C=dtydx-dtxdy;
    curlTau(:,:,t)=single(C);
    w=(1./(rho.*f)).*C;
    w(badf)=NaN;
    wE(:,:,t)=single(w);
end
end

%% ======================================================================
%                          CMEMS LOADER (minimal)
% ======================================================================
function C = load_cmems_phys_to_target(cmems_dir, Lon_t, Lat_t, tmon_t, bbox)
fn=@(s) fullfile(cmems_dir,s);
fU=fn('cmems_monthly_uo_2000_2024.nc');
fV=fn('cmems_monthly_vo_2000_2024.nc');
fML=fn('cmems_monthly_mlotst_2000_2024.nc');

lon0=double(ncread(fU,'lon')); lat0=double(ncread(fU,'lat'));
time=double(ncread(fU,'time')); tunits=ncreadatt(fU,'time','units');
t_src=cf_time_to_datetime(time,tunits);

ilon=find(lon0>=bbox.lon(1) & lon0<=bbox.lon(2));
ilat=find(lat0>=bbox.lat(1) & lat0<=bbox.lat(2));
lon=lon0(ilon); lat=lat0(ilat);

start=[min(ilon) min(ilat) 1 1]; count=[numel(ilon) numel(ilat) 1 Inf];
u=permute(ncread(fU,'uo',start,count),[2 1 4 3]);
v=permute(ncread(fV,'vo',start,count),[2 1 4 3]);

start2=[min(ilon) min(ilat) 1]; count2=[numel(ilon) numel(ilat) Inf];
mld=permute(ncread(fML,'mlotst',start2,count2),[2 1 3]);

t0=dateshift(t_src,'start','month'); t1=dateshift(tmon_t,'start','month');
[~,ia,ib]=intersect(t0(:),t1(:));
nt_t=numel(tmon_t);
u2=nan(size(u,1),size(u,2),nt_t,'single');
v2=u2; m2=u2;
u2(:,:,ib)=single(u(:,:,ia));
v2(:,:,ib)=single(v(:,:,ia));
m2(:,:,ib)=single(mld(:,:,ia));
u=u2; v=v2; mld=m2;

[Lon0,Lat0]=meshgrid(lon,lat);
ny=size(Lon_t,1); nx=size(Lon_t,2); nt=size(u,3);
Ui=nan(ny,nx,nt,'single'); Vi=Ui; MLi=Ui;
for k=1:nt
    Ui(:,:,k)=single(interp2(Lon0,Lat0,double(u(:,:,k)),Lon_t,Lat_t,'linear'));
    Vi(:,:,k)=single(interp2(Lon0,Lat0,double(v(:,:,k)),Lon_t,Lat_t,'linear'));
    MLi(:,:,k)=single(interp2(Lon0,Lat0,double(mld(:,:,k)),Lon_t,Lat_t,'linear'));
end
C.u=Ui; C.v=Vi; C.mld=MLi;
end

%% ======================================================================
%                          自相关+叠加风向
% ======================================================================
function S = seasonal_dominant_wind_box(U, V, Lon, Lat, tmon, seasons, box)
% 基于指定区域（如 monsoon_box）计算四季主导风向
% 输出为每个季节一个单位方向向量，用于在 FP 气候态图上示意性画箭头

mask = Lon >= box.lon(1) & Lon <= box.lon(2) & ...
       Lat >= box.lat(1) & Lat <= box.lat(2);

W = cosd(Lat);
W(~mask) = NaN;

S = struct('name',{seasons.name}, 'u',[],'v',[],'um',[],'vm',[]);

for k = 1:numel(seasons)
    idx = ismember(month(tmon), seasons(k).months);

    Um = mean(U(:,:,idx), 3, 'omitnan');
    Vm = mean(V(:,:,idx), 3, 'omitnan');

    wm = W;
    wm(~isfinite(Um) | ~isfinite(Vm)) = NaN;

    ubar = nansum(nansum(Um .* wm)) / nansum(nansum(wm));
    vbar = nansum(nansum(Vm .* wm)) / nansum(nansum(wm));

    spd = hypot(ubar, vbar);
    if isfinite(spd) && spd > 0
        un = ubar / spd;
        vn = vbar / spd;
    else
        un = NaN;
        vn = NaN;
    end

    S(k).u  = un;
    S(k).v  = vn;
    S(k).um = ubar;
    S(k).vm = vbar;
end
end

function plot_seasonal_panel_uniform_fp_wind(Lon,Lat,S,Smon,ttl,outpng,cfg)
if nargin < 6 || isempty(cfg), cfg = struct(); end
def.cmap=@() cmocean('balance');
def.clims=[];
def.cb_label='';
def.bbox=[];
cfg = merge_defaults(def,cfg);

if isempty(cfg.bbox)
    cfg.bbox = struct('lon',[min(Lon(:)) max(Lon(:))], ...
                      'lat',[min(Lat(:)) max(Lat(:))]);
end

dat = cat(3, S.mean);
v = dat(isfinite(dat));
if isempty(cfg.clims)
    if isempty(v)
        clim_use = [0 1];
    else
        p = prctile(v,[2 98]);
        if diff(p)==0, p=[min(v) max(v)]; end
        clim_use = p;
    end
else
    clim_use = cfg.clims;
end

f = figure('Color','w','Position',[80 80 1200 880]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

spanLon = diff(cfg.bbox.lon);
spanLat = diff(cfg.bbox.lat);

% 箭头起点：每个子图右上部
lon0 = cfg.bbox.lon(2) - 0.18*spanLon;
lat0 = cfg.bbox.lat(2) - 0.14*spanLat;

for k=1:4
    nexttile;
    m_proj('mercator','lon',cfg.bbox.lon,'lat',cfg.bbox.lat);
    m_pcolor(Lon,Lat,S(k).mean); shading flat; hold on;
    m_gshhs_i('patch',[.85 .85 .85],'edgecolor','k','linewidth',0.5);
    m_grid('box','fancy','linestyle','none','fontsize',10);
    colormap(cfg.cmap()); caxis(clim_use);
    title(S(k).name,'FontName','Times New Roman','FontSize',16,'FontWeight','bold');

    % ---- 叠加“示意性主导风向”箭头 ----
    if ~isempty(Smon(k).u) && isfinite(Smon(k).u) && isfinite(Smon(k).v)
        dlon = 0.12 * spanLon * Smon(k).u;
        dlat = 0.12 * spanLat * Smon(k).v;

        m_quiver(lon0, lat0, dlon, dlat, 0, ...
            'k', 'LineWidth', 2.0, 'MaxHeadSize', 1.8);

        % 简单文字说明
        m_text(lon0 - 0.08*spanLon, lat0 + 0.06*spanLat, ...
            'Prevailing wind', ...
            'FontSize',10,'FontName','Times New Roman', ...
            'BackgroundColor','w','Margin',2);
    end
end

cb = colorbar('Location','southoutside'); cb.Box='on';
cb.Label.String = cfg.cb_label;
sgtitle(ttl,'FontName','Times New Roman','FontSize',18,'FontWeight','bold');

if ~isempty(outpng)
    saveas(f,[outpng '.png']);
    saveas(f,[outpng '.fig']);
end
end

function plot_annual_autocorr_domain_roi(Ystack, yrs, Lat, rois, tag, outbase, sty, varargin)
% Annual autocorrelation for domain mean and ROI means.
% Ystack: ny × nx × year
% yrs   : year vector
% Output: ACF bar plots with approximate 95% confidence bounds.

P = inputParser;
addParameter(P,'maxlag', 8, @isscalar);
parse(P,varargin{:});
opt = P.Results;

yrs = yrs(:);
W = cosd(Lat);

% ---- Domain and ROI annual series ----
names = cell(numel(rois)+1,1);
TS    = cell(numel(rois)+1,1);

names{1} = 'Domain';
TS{1} = series_weighted_mean(Ystack, W, true(size(W)));
TS{1} = TS{1}(:);

for r = 1:numel(rois)
    names{r+1} = rois(r).name;
    ts = series_weighted_mean(Ystack, W, rois(r).mask);
    TS{r+1} = ts(:);
end

nPanel = numel(TS);
nRow = 2;
nCol = ceil(nPanel/nRow);

f = figure('Color','w','Position',[80 80 1350 720]);
tiledlayout(nRow,nCol,'TileSpacing','compact','Padding','compact');

ACF_all = cell(nPanel,1);
Lag_all = cell(nPanel,1);
CI_all  = nan(nPanel,1);
N_all   = nan(nPanel,1);

for i = 1:nPanel
    nexttile; hold on; box on; grid on;

    y = TS{i};
    ok = isfinite(y) & isfinite(yrs);
    y = y(ok);
    yy = yrs(ok);

    if numel(y) < 8
        text(0.1,0.5,'N too small','Units','normalized');
        title(names{i});
        apply_nonmap_style(gca, sty);
        continue
    end

    maxlag_use = min(opt.maxlag, numel(y)-2);

    [acf, lags, ci95] = acf_manual(y, maxlag_use);

    bar(lags, acf, 0.65, 'FaceColor',[0.45 0.45 0.45], 'EdgeColor','none');
    yline(0,'k-','LineWidth',1.0);
    yline(ci95,'k--','LineWidth',1.1);
    yline(-ci95,'k--','LineWidth',1.1);

    xlabel('Lag (year)');
    ylabel('Autocorrelation');
    title(sprintf('%s, N=%d', names{i}, numel(y)), ...
        'Interpreter','none');

    xlim([-0.5 maxlag_use+0.5]);
    ylim([-1 1]);

    apply_nonmap_style(gca, sty);

    ACF_all{i} = acf;
    Lag_all{i} = lags;
    CI_all(i)  = ci95;
    N_all(i)   = numel(y);
end

sgtitle(sprintf('%s annual autocorrelation', tag), ...
    'FontName','Times New Roman', ...
    'FontSize',18, ...
    'FontWeight','bold');

if ~isempty(outbase)
    saveas(f,[outbase '.png']);
    saveas(f,[outbase '.fig']);

    save([outbase '_diag.mat'], ...
        'ACF_all','Lag_all','CI_all','N_all','names','yrs','tag');
end
end

function [acf, lags, ci95] = acf_manual(y, maxlag)
% Manual autocorrelation calculation.
% This avoids using autocorr(), so it does not require Econometrics Toolbox.

y = y(:);
y = y(isfinite(y));
y = y - mean(y,'omitnan');

n = numel(y);
lags = (0:maxlag)';
acf = nan(numel(lags),1);

den = sum(y.^2,'omitnan');

for k = 0:maxlag
    if k == 0
        acf(k+1) = 1;
    else
        acf(k+1) = sum(y(1:end-k).*y(1+k:end),'omitnan') / den;
    end
end

% 白噪声近似 95% 置信界限
ci95 = 1.96 / sqrt(n);
end
end
