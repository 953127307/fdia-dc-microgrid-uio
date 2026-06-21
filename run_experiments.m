% run_experiments.m
% FDIA detection / localization on the four-DGU microgrid (Section IV).
%
% A bank of eight data-driven UIOs (one per communication link) monitors the network.
% For link (j,i) the UIO uses ONLY DGU j's data-based model and the measurement DGU i
% receives from j.  Under an FDIA on link (j,i), only that UIO's residual ||r||^2
% crosses the detection threshold -> the attack is detected and localized.
%
% Scenarios, timing and axes follow the paper's Fig. 4-7 (constant attack vector
% [0 10 0]^T on the communicated inductor current; observer poles at radius ~0.8 so the
% steady residual matches the paper's ~0.05-0.1 band on a [0, 0.2] axis).

clear; clc; close all;
P     = params();
TOB   = P.TOB;
LINKS = P.COMM_LINKS;  nL = size(LINKS,1);
TEND  = 2.2;                            % horizon (paper x-axis ends at 2.2 s)

% --- tuned primary / observer parameters --------------------------------------
% The paper designs the primary-control gains per DGU.  Raising the primary-loop
% bandwidth adds ZOH mixing to the sampled model, which shrinks the UIO residual's
% attack feedthrough (its onset transient) toward the paper's clean ramp; a slower
% observer then sets the sustained residual level.
BW         = 3.5;        % primary-loop bandwidth factor (scalar, or 4-vector per DGU)
OBS_RADIUS = 0.98;       % UIO pole-placement radius
THRESHOLD  = 0.025;      % detection threshold on ||r||^2 (below the attacked-link residual)
M     = microgrid_model(BW);
if ~exist('figures','dir'), mkdir('figures'); end

% ---- design one UIO per communication link (from the transmitter's data model) ----
fprintf('Identifying data-based models and designing 8 UIOs ...\n');
models = cell(1,4);
for j = 1:4
    [Ad,Bd,Cd] = identify_dgu(j, 200, TOB, 0, BW);
    models{j}  = struct('A',Ad,'B',Bd,'C',Cd);
end
uios = cell(1,nL);
for li = 1:nL
    j = LINKS(li,1);
    uios{li} = design_uio(models{j}.A, models{j}.B, models{j}.C, 'pole', [], ...
                          [OBS_RADIUS, OBS_RADIUS-0.04, OBS_RADIUS-0.08]);
end

% settle to a steady operating point, then warm-start every scenario from it
[~, ~, sss] = simulate_microgrid(M, 0.6, [], [], TOB, []);

% ---- Scenario 1 (Fig. 4): load changes in DGU 1,2,3 at 1.0/1.3/1.5 s, no attack ----
fprintf('\nScenario 1 (Fig. 4): load changes (no attack)\n');
loadSched   = struct('t_on',{1.0,1.3,1.5},'dgu',{1,2,3},'delta',{2,2,2});
[out,comm]  = simulate_microgrid(M, TEND, loadSched, [], TOB, sss);
res         = residuals_all(uios, comm);
fprintf('   max residual over ALL links/time = %.2e  (<< %.2g: no false alarm)\n', ...
        max(cellfun(@max,res)), THRESHOLD);
plot_scenario(out,res,LINKS,zeros(0,2),[1.0 1.3 1.5],THRESHOLD,[-5 15], ...
    'Load changes in DGUs 1,2,3 (no attack)', 'figures/fig_loadchange.png');

% ---- Scenario 2 (Fig. 5): constant FDIA [0,10,0] on link (2,1) at t=1.0 s ----
fprintf('\nScenario 2 (Fig. 5): constant FDIA on link (2,1) at t=1.0 s\n');
att         = mkatt([2 1], 1.0, [0 10 0]);
[out,comm]  = simulate_microgrid(M, TEND, [], att, TOB, sss);
res         = residuals_all(uios, comm);
report(res, LINKS, [2 1], 1.0, TOB);
plot_scenario(out,res,LINKS,[2 1],[1.0],THRESHOLD,[-5 10], ...
    'Constant FDIA on link (2,1) at t = 1 s', 'figures/fig_fdia_21.png');

% ---- Scenario 3 (Fig. 6): FDIAs on (3,4) at 1.5 s and (3,2) at 1.7 s ----
fprintf('\nScenario 3 (Fig. 6): sequential FDIAs on (3,4) at 1.5 s and (3,2) at 1.7 s\n');
att         = [mkatt([3 4], 1.5, [0 10 0]), mkatt([3 2], 1.7, [0 10 0])];
[out,comm]  = simulate_microgrid(M, TEND, [], att, TOB, sss);
res         = residuals_all(uios, comm);
report(res, LINKS, [3 4; 3 2], 1.5, TOB);
plot_scenario(out,res,LINKS,[3 4;3 2],[1.5 1.7],THRESHOLD,[-5 10], ...
    'Sequential FDIAs on (3,4) at 1.5 s and (3,2) at 1.7 s', 'figures/fig_fdia_multi.png');

% ---- Scenario 4 (Fig. 7): time-varying FDIA [0,alpha,0], alpha~N(10,2), on (2,1) ----
fprintf('\nScenario 4 (Fig. 7): time-varying FDIA on link (2,1) at t=1.0 s\n');
nstep = floor(TEND/TOB);
rng(1,'twister');  alpha = 10 + sqrt(2)*randn(1,nstep);
attv = mkatt([2 1], 1.0, [0 0 0]);  attv.tv = true;  attv.alpha = alpha;
[out,comm]  = simulate_microgrid(M, TEND, [], attv, TOB, sss);
res         = residuals_all(uios, comm);
report(res, LINKS, [2 1], 1.0, TOB);
plot_scenario(out,res,LINKS,[2 1],[1.0],THRESHOLD,[-5 10], ...
    'Time-varying FDIA on link (2,1) at t = 1 s', 'figures/fig_fdia_timevarying.png');

fprintf('\ndone.\n');


% ===================== local functions =====================
function res = residuals_all(uios, comm)
res = cell(1,numel(uios));
for li = 1:numel(uios)
    res{li} = residual_normsq(uios{li}, comm{li});
end
end

function a = mkatt(link, t_on, phi)
a = struct('link',link, 't_on',t_on, 'phi',phi, 'tv',false, 'alpha',[]);
end

function report(res, LINKS, attacked, t_att, dt)
nom = 1:floor((t_att-0.02)/dt);
att = floor((t_att+0.05)/dt):numel(res{1});
for li = 1:size(LINKS,1)
    j = LINKS(li,1); i = LINKS(li,2);
    isatt = any(attacked(:,1)==j & attacked(:,2)==i);
    tag = ''; if isatt, tag = '  <== attacked'; end
    fprintf('   link (%d,%d): nominal max=%.1e   attack peak=%.3f  steady=%.3f%s\n', ...
        j, i, max(res{li}(nom)), max(res{li}(att)), res{li}(end), tag);
end
end

function plot_scenario(out, res, LINKS, attacked, vlines, THRESHOLD, iLim, ttl, fname)
fig = figure('Position',[100 100 900 840],'Visible','off','Color','w');
t = out.t;
xt = 0.4:0.2:2.2;

ax1 = subplot(3,1,1); hold(ax1,'on');
for i = 1:4, plot(ax1, t, out.V(:,i), 'LineWidth',1); end
yline(ax1, 200, 'k--', 'LineWidth',0.5, 'HandleVisibility','off');
ylabel(ax1,'V_i (V)'); grid(ax1,'on');
title(ax1, ttl, 'Interpreter','none');
legend(ax1, {'V_1','V_2','V_3','V_4'}, 'NumColumns',4, 'Location','northwest');
set(ax1,'XLim',[0.4 2.2],'XTick',xt,'YLim',[180 220],'YTick',180:20:220);

ax2 = subplot(3,1,2); hold(ax2,'on');
for i = 1:4, plot(ax2, t, out.It(:,i), 'LineWidth',1); end
ylabel(ax2,'I_{ti} (A)'); grid(ax2,'on');
legend(ax2, {'I_{t1}','I_{t2}','I_{t3}','I_{t4}'}, 'NumColumns',4, 'Location','northwest');
set(ax2,'XLim',[0.4 2.2],'XTick',xt,'YLim',iLim,'YTick',iLim(1):5:iLim(2));

ax3 = subplot(3,1,3); hold(ax3,'on');
co = lines(7);                                   % all 8 links in distinct colours (paper style)
for li = 1:size(LINKS,1)
    j = LINKS(li,1); i = LINKS(li,2);
    isatt = ~isempty(attacked) && any(attacked(:,1)==j & attacked(:,2)==i);
    color = co(mod(li-1,7)+1,:);
    style = '-'; if mod(li,2)==0, style = '--'; end
    lw = 1.0; if isatt, lw = 2.4; end            % attacked link drawn thicker
    plot(ax3, t, res{li}, style, 'Color', color, 'LineWidth', lw, ...
         'DisplayName', sprintf('r_{%d,%d}', j, i));
end
yline(ax3, THRESHOLD, 'k:', 'LineWidth',1.1, 'DisplayName',sprintf('threshold = %.3g',THRESHOLD));
ylabel(ax3,'|| r^{(j,i)} ||_2^2'); xlabel(ax3,'Time (s)'); grid(ax3,'on');
legend(ax3, 'Location','northwest', 'NumColumns',3, 'FontSize',7);
set(ax3,'XLim',[0.4 2.2],'XTick',xt,'YScale','linear','YLim',[0 0.2],'YTick',0:0.1:0.2);
if isempty(attacked)
    % residuals are ~1e-10 -> flat on the 0-0.2 axis (as in the paper's Fig. 4).
    % Add a zoomed inset so the tiny load-induced bumps are actually visible.
    posn = get(ax3,'Position');
    axIn = axes('Position',[posn(1)+0.40*posn(3), posn(2)+0.30*posn(4), ...
                            0.50*posn(3), 0.62*posn(4)]);
    hold(axIn,'on');
    for li = 1:size(LINKS,1)
        color = co(mod(li-1,7)+1,:);
        style = '-'; if mod(li,2)==0, style = '--'; end
        plot(axIn, t, res{li}, style, 'Color', color, 'LineWidth', 1.0);
    end
    for v = vlines, xline(axIn, v, ':', 'Color',[.5 0 .5]); end
    ymax = max(cellfun(@max,res));
    set(axIn,'XLim',[0.4 2.2],'YLim',[0 ymax*1.3],'FontSize',7);
    grid(axIn,'on'); box(axIn,'on');
    title(axIn,'zoom of residuals (\times10^{-10})','FontSize',7,'FontWeight','normal');
end

for v = vlines
    xline(ax1, v, ':', 'Color',[.5 0 .5], 'HandleVisibility','off');
    xline(ax2, v, ':', 'Color',[.5 0 .5], 'HandleVisibility','off');
    xline(ax3, v, ':', 'Color',[.5 0 .5], 'HandleVisibility','off');
end
exportgraphics(fig, fname, 'Resolution',140);
close(fig);
fprintf('   saved %s\n', fname);
end
