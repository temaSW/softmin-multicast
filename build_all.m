% BUILD_ALL  Render all seven figures and five numerical tables of R3.
% Run this file (F5) or type build_all. No simulations, solvers or toolboxes.
% Input: saved MAT measurements in data/ and formatting in layout/.
% Output: results/. CSV exports are never used as inputs.
% Equation and section numbers refer to the paper cited in README.md.
% build_plot_data and build_tables aggregate measurements. render_plot and
% render_table consume the same values that are exported to CSV and TeX.
build_r3(fileparts(mfilename('fullpath')));

function build_r3(root)
    data = fullfile(root,'data');
    plots = {'softmin_beta_dependencies_selected025_trials1000.pdf', ...
        'softmin_starts_dependencies_selected025_trials1000.pdf', ...
        'gain_vs_M_vs_K_heatmap_trials5.pdf','sumrate_vs_snr_compact_1x3.pdf', ...
        'sumrate_p10_vs_snr_compact_1x3.pdf','ecdf_rsma_zf_compact_1x3.pdf', ...
        'csit_worst_common_rate_heatmaps.pdf'};
    out = fullfile(root,'results');
    if ~isfolder(out), mkdir(out); end
    % Stage all outputs before replacing existing exports.
    stage = tempname;
    mkdir(stage);
    clean = onCleanup(@()rmdir(stage,'s'));
    D=build_plot_data(data,stage);
    % Positive IDs are figures, negative IDs are tables. Follow manuscript order.
    order = [-1 1 2 -3 -6 3 -7 -8 4 5 6 7];
    tables=build_tables(data,fullfile(root,'layout'),stage,-order(order<0));
    combined = fullfile(stage,'R3_all.pdf');
    lines = strings(numel(order),1);
    for page=1:numel(order)
        id=order(page);
        f=figure('Visible','off','Color','white','Units','pixels', ...
            'Position',[40 40 1220 490],'MenuBar','none','ToolBar','none', ...
            'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',15, ...
            'DefaultTextFontName','Times New Roman','DefaultAxesBox','on');
        release = onCleanup(@()delete(f));
        if id<0
            stem=sprintf('T%d',-id); filename=[stem '.pdf'];
            block=tables{-id};
            render_table(f,-id,block);
            write_text(fullfile(stage,[stem '.tex']),block);
        else
            stem=sprintf('F%d',id); filename=plots{id};
            render_plot(f,id,D);
        end
        for a=reshape(findall(f,'Type','axes'),1,[])
            if ~isempty(a.Toolbar), a.Toolbar.Visible='off'; end
        end
        f.Name=stem; f.NumberTitle='off'; drawnow;
        exportgraphics(f,fullfile(stage,filename),'ContentType','vector','BackgroundColor','white');
        exportgraphics(f,combined,'ContentType','vector','BackgroundColor','white','Append',page>1);
        f.MenuBar='figure'; f.ToolBar='auto';
        savefig(f,fullfile(stage,[stem '.fig']),'compact');
        lines(page)=sprintf('%02d   %s   %s',page,stem,filename);
        fprintf('%s\n',lines(page));
        clear release
    end
    write_text(fullfile(stage,'checks.txt'),strjoin(["R3 | MATLAB | 7 figures, 5 numerical tables"; ...
        "All numeric inputs: archived MAT data. No simulation. CSV files are exports."; ...
        "F1/F2: gainSamples and timeSamples, 1000 channels x 500 settings."; ...
        "F3: gains, 1000 channels x 36 pairs x 5 methods. dB after averaging."; ...
        "F4/F5/F6: samples, 1000 channels x 3 dimensions x 5 methods x 31 SNRs. ECDF at 20 dB."; ...
        "F7: commonRate, 1000 paired channels x 36 conditions x 2 methods."; ...
        "T1: continuation/M*.mat, 100 channels per dimension, 11 stages."; ...
        "T3: continuation/matched_gains.mat, best of 5 starts, 18 paired comparisons."; ...
        "T6: sdr_tuaa_softmin_small.mat, 9 archived means. R3 rounding."; ...
        "T7: timing/fixture_*.mat and session_*.mat, 3 sessions x 2 passes."; ...
        "T8: rowspace/quality.mat and session_*.mat, 15 pairs x 100 channels."; lines],newline));
    copyfile(fullfile(stage,'*'),out,'f');
    fprintf('Saved %s\n',fullfile(out,'R3_all.pdf'));
end

function write_text(file,s)
    fid=fopen(file,'w','n','UTF-8');
    assert(fid>=0,'Cannot write %s',file);
    closeFile=onCleanup(@()fclose(fid));
    fprintf(fid,'%s\n',s);
end

function render_table(f,n,block)
    % The PDF and FIG use the exact same rows as the generated TeX fragment.
    caption=regexp(block,'\\caption\{([^}]+)\}','tokens','once');
    body=extractBefore(extractAfter(block,'\midrule'),'\bottomrule');
    body=regexprep(strrep(body,'\midrule',' '),'\s+',' ');
    rows=strtrim(regexp(body,'\\\\','split'));
    rows=rows(~cellfun('isempty',rows));
    switch n
        case 1
            headers={'Stage $j$','Mean $F_j$','Mean $d_j$'};
            widths=[.27 .32 .41]; w=760; numRows=11;
        case 3
            headers={'Constant $\mu$','$M=K=4$','$M=K=16$','$M=K=64$'};
            widths=[.28 .24 .24 .24]; w=910; numRows=6;
        case 6
            headers={'$M$','$K$','SDR: RI','SDR: $\bar F$','SDR: time (s)','Softmin: $\bar F$','$\Delta_{\rm SDR}$ (%)','Softmin: time (s)'};
            widths=[.06 .06 .11 .13 .155 .145 .145 .195]; w=1220; numRows=9;
        case 7
            headers={'$M=K$','Method','$N_s/S/I_{\max}$','$\bar F$','Time (ms) $\pm$ SD'};
            widths=[.12 .245 .19 .115 .33]; w=1080; numRows=12;
        case 8
            headers={'$M$ / $K$','2','4','8','16','32'};
            widths=[.20 repmat(.16,1,5)]; w=1040; numRows=5;
    end
    if n==3, caption{1}=[caption{1} '   |   Mean relative loss (%)']; end
    if n==1, caption{1}=[caption{1} '   |   M = K = 64']; end
    assert(numel(rows)==numRows,'Unexpected row count in table %d: %d',n,numel(rows));
    cells=cell(numel(rows)+1,numel(headers)); cells(1,:)=headers;
    for j=1:numel(rows)
        vals=strtrim(strsplit(rows{j},'&','CollapseDelimiters',false));
        assert(numel(vals)==size(cells,2),'Wrong column count in T%d',n)
        cells(j+1,:)=vals;
    end
    lineCounts=max(cellfun(@(s)1+count(s,newline),cells),[],2);
    rowH=25*lineCounts+19; rowH(1)=49;
    h=sum(rowH)+90; f.Position(3:4)=[w h];
    ax=axes(f,'Units','normalized','Position',[0 0 1 1], ...
        'XLim',[0 w],'YLim',[0 h],'YDir','reverse','Visible','off');
    hold(ax,'on')
    rectangle(ax,'Position',[0 0 w h],'EdgeColor','none','FaceColor','white');
    navy=[.07 .19 .31]; accent=[.02 .39 .44];
    text(ax,12,28,sprintf('TABLE %d',n),'Color',accent,'FontWeight','bold', ...
        'FontSize',13,'FontName','Arial','Interpreter','none')
    text(ax,137,28,caption{1},'Color',navy,'FontWeight','bold', ...
        'FontSize',16,'Interpreter','none')
    y=[60;60+cumsum(rowH)]; x=10+(w-20)*[0 cumsum(widths)];
    for j=1:size(cells,1)
        if j == 1
            fill = navy;
            ink = [1 1 1];
        elseif mod(j,2) == 0
            fill = [.945 .965 .976];
            ink = navy;
        else
            fill = [1 1 1];
            ink = navy;
        end
        rectangle(ax,'Position',[10 y(j) w-20 rowH(j)],'FaceColor',fill,'EdgeColor','none');
        for k=1:size(cells,2)
            s=cells{j,k};
            if isempty(s), continue; end
            left=n==7 && k==2;
            if left, px=x(k)+13; align='left'; else, px=mean(x(k:k+1)); align='center'; end
            s=strrep(s,'---','—');
            interp='none';
            if contains(s,'$')
                interp='latex';
                s=strrep(strrep(s,'\lVert','\|'),'\rVert','\|');
                s=strrep(s,'\operatorname{grad}','\mathrm{grad}');
                s=strrep(strrep(s,'\mathcal O','\mathcal{O}'),'\mathcal K','\mathcal{K}');
                s=strrep(s,'%','\%');
            end
            label=text(ax,px,mean(y(j:j+1)),s,'Interpreter',interp,'HorizontalAlignment',align, ...
                'VerticalAlignment','middle','FontSize',14,'Color',ink);
            if j==1 && strcmp(interp,'none'), label.FontWeight='bold'; end
            while label.Extent(3)>x(k+1)-x(k)-18 && label.FontSize>10
                label.FontSize=label.FontSize-0.5;
            end
        end
    end
    line(ax,[10 w-10],[y(end) y(end)],'Color',accent,'LineWidth',1.2);
end


function D=build_plot_data(data,stage)
    % Only per-realization MAT arrays supply the figures. CSVs are outputs.
    keys=["softmin","lpa_sd","tuaa","mbf","svd"];
    D.methods=["Softmin","LPA-SD","TUAA","MBF","SVD"];
    [D.F1_F2,D.sensitivity]=sweep_data(data);
    D.F3=gain_data(data,keys,D.methods);
    [D.F4_F5,D.F6]=rate_data(data,keys,D.methods);
    D.F7=csit_data(data);
    for key=["F1_F2","F3","F4_F5","F6","F7","sensitivity"]
        t=D.(key);
        writetable(t,fullfile(stage,key+".csv"));
        fprintf('%s: exported %d rows from MAT samples.\n',key,height(t));
    end
end

function [points,stats]=sweep_data(data)
    % Figures 1 and 2, Sec. 3.4. Axes are channel, beta_mu, N_s, M.
    % R3 uses the small sweep for M=4.
    files={'softmin_beta_mu_starts_square_small_trials1000.mat', ...
           'softmin_beta_mu_starts_square_trials1000.mat'};
    selected={[2 4 8],[16 64]};
    values=zeros(500,6); summary=zeros(5,4); idx=0;
    for file=1:2
        a=load(fullfile(data,files{file}),'M_list','betaMu_list','starts_list', ...
            'completedM','gainSamples','timeSamples');
        beta=a.betaMu_list(:); starts=a.starts_list(:);
        assert(isequal(size(a.gainSamples),[1000 10 10 3]) && ...
            isequal(size(a.timeSamples),size(a.gainSamples)) && ...
            isequal(starts,(1:10)') && all(abs(beta-(1:10)'/20)<1e-12), ...
            'Unexpected sweep dimensions in %s',files{file});
        [betaGrid,startGrid]=ndgrid(beta,starts);
        for m=selected{file}
            j=find(a.M_list==m);
            assert(isscalar(j) && a.completedM(j),'Incomplete sweep for M=%d',m);
            Fsamples=a.gainSamples(:,:,:,j); timeSamples=a.timeSamples(:,:,:,j);
            assert(all(isfinite(Fsamples) & Fsamples>=0 & isfinite(timeSamples) & timeSamples>=0,'all'),'Invalid sweep samples');
            meanF=reshape(mean(Fsamples,1),10,10); meanTime=reshape(mean(timeSamples,1),10,10);
            assert(all(meanF(:,1)>0) && meanTime(5,5)>0,'Missing sweep baseline');
            relative=100*(meanF./meanF(:,1)-1);
            values(idx*100+(1:100),:)=[repmat(m,100,1) betaGrid(:) startGrid(:) meanF(:) meanTime(:) relative(:)];
            idx=idx+1;
            summary(idx,:)=[m 100*(meanF(5,10)/meanF(5,5)-1) meanTime(5,10)/meanTime(5,5) 100*(1-meanF(5,5)/max(meanF(:)))];
        end
    end
    points=array2table(values,'VariableNames',{'M','beta','starts','mean_F','mean_s','relative_to_one_pct'});
    stats=array2table(summary,'VariableNames', ...
        {'M','gain_10_vs_5_pct','time_ratio_10_vs_5','deficit_vs_grid_best_pct'});
end

function points=gain_data(data,keys,labels)
    % Figure 3, Sec. 4.3. Average F(vc) from Eq. (5) in linear units
    % before converting the mean to dB. Axes are channel, method, (M,K).
    a=load(fullfile(data,'gains.mat'),'gains','pairs','methods');
    [found,methodIndex]=ismember(keys,string(a.methods));
    assert(all(found) && isequal(size(a.gains),[1000 5 36]) && isequal(size(a.pairs),[36 2]));
    assert(all(isfinite(a.gains) & a.gains>=0,'all'),'Invalid multicast gains');
    avg=reshape(mean(a.gains(:,methodIndex,:),1),[],1);
    assert(all(avg>0),'Zero mean gain cannot be plotted in dB');
    points=table(repelem(a.pairs(:,1),5),repelem(a.pairs(:,2),5),repmat(labels',36,1), ...
        avg,10*log10(avg),'VariableNames',{'M','K','method','F','dB'});
end

function [curves,distributions]=rate_data(data,keys,labels)
    % Figures 4-6, Sec. 4.4. Each R includes the common rate in Eq. (1)
    % and all K private rates at the power split from Eq. (4).
    file='paired_all_methods_n1000_beta025_globalzf_powerfix_continuation.mat';
    a=load(fullfile(data,file),'cfg','completedPerM','samples');
    dims=a.cfg.MList(:); snr=a.cfg.snrDb(:);
    assert(isequal(dims,[4;16;64]) && isequal(snr,(0:30)') && ...
        isequal(a.completedPerM(:),1000*ones(3,1)),'Incomplete RSMA experiment');
    at20 = snr == 20;
    stats=cell(3,5); dist=cell(3,5);
    for i=1:3
        for j=1:5
            R=a.samples.(keys(j)+"_zf"){i};
            assert(isequal(size(R),[1000 31]) && all(isfinite(R),'all'),'Invalid paired RSMA rates');
            % All three views use the same channel realizations for each method.
            stats{i,j}=table(repmat(dims(i),31,1),snr,repmat(labels(j),31,1), ...
                mean(R,1)',prctile(R,10,1)','VariableNames',{'M','SNR_dB','method','mean_SE','p10_SE'});
            count=size(R,1);
            dist{i,j}=table(repmat(dims(i),count,1),repmat(labels(j),count,1), ...
                sort(R(:,at20)),(1:count)'/count,'VariableNames',{'M','method','SE_20dB','probability'});
        end
    end
    stats=stats.'; dist=dist.';
    curves=vertcat(stats{:}); distributions=vertcat(dist{:});
end

function points=csit_data(data)
    % Figure 7, Sec. 4.5. Rc is evaluated on H after precoder design on Hhat.
    % Axes are paired channel, method, SNR, epsilon, dimension.
    a=load(fullfile(data,'grid_results.mat'),'cfg','commonRate');
    dims=a.cfg.MList(:); snr=a.cfg.snrDb(:); errors=a.cfg.errorLevels(:);
    [found,idx]=ismember(["softmin","lpa_sd"],string(a.cfg.methods));
    assert(all(found) && isequal(dims,[4;16;64]) && isequal(snr,[10;20;30]) && ...
        isequal(errors,[0;.01;.05;.1]) && isequal(size(a.commonRate),[1000 2 3 4 3]));
    assert(all(isfinite(a.commonRate),'all'),'Invalid common rates');
    % Output rows run over SNR first, then dimension, then error level.
    x=permute(a.commonRate(:,idx,:,:,:),[1 3 5 4 2]);
    avg=reshape(mean(x,1),36,2);
    delta=reshape(mean(x(:,:,:,:,1)-x(:,:,:,:,2),1),36,1);
    [s,m,e]=ndgrid(snr,dims,errors);
    points=table(m(:),s(:),e(:),avg(:,1),avg(:,2),delta, ...
        'VariableNames',{'M','SNR_dB','NMSE','Softmin','LPA_SD','difference'});
end

function render_plot(f,n,D)
    methods=D.methods;
    colors=[0 .36 .67; .85 .26 .07; .92 .64 .04; .50 .16 .57; .30 .56 .15];
    markers={'o','x','s','d','^'};
    dims=[4 16 64];
    switch n
        case 1
            f.Position(3:4)=[1350 605];
            tl=tiledlayout(f,2,5,'TileSpacing','compact','Padding','compact');
            sizes=[2 4 8 16 64]; t=D.F1_F2;
            for k=1:5
                d=sortrows(t(t.M==sizes(k) & t.starts==5,:),'beta');
                assert(height(d)==10 && d.beta(5)==.25);
                ax=nexttile(tl,k);
                smooth_line(ax,d.beta,d.mean_F,colors(1,:),'o');
                axis(ax,'padded'); xlim(ax,[.02 .53]); xticks(ax,[.1 .2 .3 .4 .5]);
                title(ax,sprintf('M = K = %d',sizes(k)))
                if k==1, ylabel(ax,'Mean minimum gain'); end
                ax=nexttile(tl,k+5);
                smooth_line(ax,d.beta,d.mean_s,[.08 .48 .25],'o');
                axis(ax,'padded'); xlim(ax,[.02 .53]); xticks(ax,[.1 .2 .3 .4 .5]);
                xlabel(ax,'\beta_{\mu}'); if k==1, ylabel(ax,'Mean runtime (s)'); end
            end
        case 2
            f.Position(3:4)=[1150 400];
            tl=tiledlayout(f,1,1,'Padding','compact'); ax=nexttile(tl);
            sizes=[2 4 8 16 64]; t=D.F1_F2;
            curves=gobjects(1,5);
            for k=1:5
                d=sortrows(t(t.M==sizes(k) & t.beta==.25,:),'starts');
                assert(isequal(d.starts,(1:10)'));
                curves(k)=smooth_line(ax,d.starts,d.relative_to_one_pct,colors(k,:),markers{k});
            end
            xticks(ax,1:10); xlim(ax,[.8 10.2]); ylim(ax,[-.06 2.2])
            xlabel(ax,'Number of starts, N_s'); ylabel(ax,'Relative gain over one start (%)')
            add_legend(ax,curves,compose('M = K = %d',sizes),'north')
        case 3
            f.Position(3:4)=[1320 425];
            tl=tiledlayout(f,1,5,'TileSpacing','compact','Padding','compact');
            sizes=[2 4 8 16 32 64]; t=D.F3;
            bounds=[min(t.dB) max(t.dB)];
            for k=1:5
                d=sortrows(t(t.method==methods(k),:),{'M','K'});
                assert(isequal(d.M,repelem(sizes',6)) && isequal(d.K,repmat(sizes',6,1)));
                ax=nexttile(tl);
                im=imagesc(ax,reshape(d.dB,6,6),bounds); im.Interpolation='bilinear';
                axis(ax,'square'); ax.YDir='normal'; ax.Layer='top';
                xticks(ax,1:6); xticklabels(ax,string(sizes));
                yticks(ax,1:6); yticklabels(ax,string(sizes));
                if k==1, ylabel(ax,'K'); else, yticklabels(ax,{}); end
                xlabel(ax,'M'); title(ax,methods(k));
            end
            colormap(f,turbo(256)); cb=colorbar(ax); cb.Layout.Tile='south';
            cb.Label.String='Mean minimum gain (dB)';
        case {4,5,6}
            tl=tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
            labels={'Mean sum SE (bit/s/Hz)','10th percentile of sum SE (bit/s/Hz)','ECDF'};
            curves=gobjects(1,5);
            for i=1:3
                ax=nexttile(tl); hold(ax,'on'); grid(ax,'on');
                for k=1:5
                    if n==6
                        t=D.F6; d=sortrows(t(t.M==dims(i) & t.method==methods(k),:),'probability');
                        assert(height(d)==1000 && issorted(d.SE_20dB) && d.probability(end)==1);
                        x=[d.SE_20dB(1);d.SE_20dB]; y=[0;d.probability];
                        idx=round(linspace(1,numel(x),12));
                    else
                        t=D.F4_F5; d=sortrows(t(t.M==dims(i) & t.method==methods(k),:),'SNR_dB');
                        assert(isequal(d.SNR_dB,(0:30)'));
                        x=d.SNR_dB; idx=k:5:31;
                        if n==4, y=d.mean_SE; else, y=d.p10_SE; end
                    end
                    curves(k)=plot(ax,x,y,'Color',colors(k,:),'LineWidth',1.25+1.35*(k==1), ...
                        'Marker',markers{k},'MarkerIndices',idx,'MarkerSize',5+2*(k==1));
                end
                if i==1, ylabel(ax,labels{n-3}); end
                label=sprintf('M = K = %d',dims(i));
                if n==6
                    xlabel(ax,'Sum SE (bit/s/Hz)'); ylim(ax,[0 1]); label=sprintf('M = K = %d,  SNR = 20 dB',dims(i));
                else
                    xlabel(ax,'SNR (dB)'); xlim(ax,[0 30]); ax.YLimitMethod='padded';
                    limits=ylim(ax); ylim(ax,[0 limits(2)]);
                end
                title(ax,label)
            end
            add_legend(ax,curves,methods,'south')
        case 7
            f.Position(3:4)=[1120 780];
            tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
            t=D.F7; errors=[0 .01 .05 .1]; limit=max(.01,ceil(100*max(abs(t.difference)))/100);
            palette=interp1([0 .5 1],[.76 .22 .12;1 1 1;.12 .40 .68],linspace(0,1,257));
            colormap(f,palette);
            for k=1:4
                d=sortrows(t(t.NMSE==errors(k),:),{'SNR_dB','M'});
                assert(isequal(d.M,repmat(dims',3,1)) && isequal(d.SNR_dB,repelem([10;20;30],3)))
                ax=nexttile(tl); imagesc(ax,reshape(d.difference,3,3),[-limit limit]);
                xticks(ax,1:3); xticklabels(ax,{'10','20','30'});
                yticks(ax,1:3); yticklabels(ax,string(dims)); ax.TickLength=[0 0];
                xlabel(ax,'SNR (dB)'); ylabel(ax,'M = K');
                if k==1, title(ax,'Perfect CSIT, \epsilon = 0')
                else, title(ax,['Imperfect CSIT, \epsilon = ' num2str(errors(k))]); end
                for j=1:9
                    [r,c]=ind2sub([3 3],j);
                    ink=[.08 .12 .17]; if abs(d.difference(j))>.7*limit, ink=[1 1 1]; end
                    text(ax,c,r,sprintf('S   %.2f\nL   %.2f',d.Softmin(j),d.LPA_SD(j)), ...
                        'HorizontalAlignment','center','Color',ink,'FontName','Arial','FontSize',13);
                end
            end
            cb=colorbar(ax); cb.Layout.Tile='east';
            cb.Label.String='Softmin (S) − LPA-SD (L), bit/s/Hz';
    end
end

function curve=smooth_line(ax,x,y,color,marker)
    % PCHIP is used only to join the ten archived markers, as in R3.
    hold(ax,'on'); grid(ax,'on')
    xx=linspace(x(1),x(end),300);
    curve=plot(ax,xx,pchip(x,y,xx),'LineWidth',1.65,'Color',color);
    plot(ax,x,y,marker,'MarkerFaceColor',color,'MarkerSize',5,'Color',color);
    plot(ax,x(5),y(5),'p','MarkerFaceColor',[.85 .12 .06], ...
        'MarkerSize',13,'MarkerEdgeColor',[.16 .13 .10]);
end

function add_legend(ax,curves,labels,side)
    lg=legend(ax,curves,labels,'Orientation','horizontal','NumColumns',5,'Box','off','FontSize',15);
    lg.Layout.Tile=side;
end

function blocks=build_tables(data,layout,stage,ids)
    % No article, reference CSVs or older exports are read here.
    blocks=cell(1,8);
    for n=ids
        stem=sprintf('T%d',n);
        template=strtrim(fileread(fullfile(layout,[stem '.tex'])));
        switch n
            case 1, [summary,rows]=stage_summary(fullfile(data,'continuation'));
            case 3, [summary,rows]=loss_summary(fullfile(data,'continuation'));
            case 6, [summary,rows]=sdr_summary(data);
            case 7, [summary,rows]=timing_summary(fullfile(data,'timing'));
            case 8, [summary,rows]=row_space_summary(fullfile(data,'rowspace'));
            otherwise, error('Unsupported numerical table T%d.',n)
        end
        assert(count(template,'%ROWS%')==1,'Expected one row placeholder in %s',stem);
        for col=1:width(summary)
            v=summary{:,col};
            if isnumeric(v), assert(all(isfinite(v)),'Non-finite data in %s',stem); end
        end
        writetable(summary,fullfile(stage,[stem '.csv']));
        blocks{n}=strrep(template,'%ROWS%',strjoin(rows,newline));
        fprintf('%s: aggregated %d records from archived measurements.\n',stem,height(summary));
    end
end

function [summary,rows]=stage_summary(folder)
    % The selected best start is fixed across all 11 stages of a channel.
    % Table 1, Sec. 3.2. Average F_j and phase-invariant d_j over channels.
    dims=[4 16 64]; values=zeros(33,4);
    for i=1:3
        m=dims(i);
        a=load(fullfile(folder,sprintf('M%d.mat',m)),'gain','movement');
        assert(isequal(size(a.gain),[100 11]) && isequal(size(a.movement),[100 11]));
        values((i-1)*11+(1:11),:)=[repmat(m,11,1),(1:11)',mean(a.gain,1)',mean(a.movement,1)'];
    end
    summary=array2table(values,'VariableNames',{'M','stage','mean_F','mean_displacement'});
    % R3 displays M=64. The accompanying CSV retains all three dimensions.
    shown=summary(summary.M==64,:);
    rows=cell(11,1);
    for j=1:11
        d=shown.mean_displacement(j);
        if d<.1, textD=['$' scientific(d) '$']; else, textD=sprintf('%.2f',d); end
        rows{j}=[sprintf('%d & %.2f & %s',j,shown.mean_F(j),textD) '\\'];
    end
end

function s=scientific(x)
    parts=strsplit(sprintf('%.2e',x),'e');
    s=[parts{1} '\times10^{' int2str(str2double(parts{2})) '}'];
end

function [summary,rows]=loss_summary(folder)
    % Table 3, Sec. 3.4. Maximize F over starts before averaging losses.
    % Axes are channel, start, [fixed mu ratio], dimension.
    a=load(fullfile(folder,'matched_gains.mat'),'dims','ratios','continuationGains','fixedGains');
    dims=a.dims; ratios=a.ratios;
    assert(isequal(dims,[4 16 64]) && isequal(ratios,[1 .1 .01 .001 .0001 .000001]));
    assert(isequal(size(a.continuationGains),[100 5 3]) && isequal(size(a.fixedGains),[100 5 6 3]));
    assert(all(isfinite(a.continuationGains) & a.continuationGains>=0,'all') && ...
        all(isfinite(a.fixedGains) & a.fixedGains>=0,'all'),'Invalid T3 gains');
    labels={'\mu_0','\mu_0/10','\mu_0/10^2','\mu_0/10^3','\mu_0/10^4','\mu_0/10^6'};
    values=zeros(18,5); losses=zeros(6,3);
    for i=1:3
        Fcont=max(a.continuationGains(:,:,i),[],2);
        assert(all(Fcont>0),'Zero continuation gain in T3');
        for j=1:6
            Ffixed=max(a.fixedGains(:,:,j,i),[],2);
            % Compare the two independently selected winners on the same channel.
            losses(j,i)=100*mean((Fcont-Ffixed)./Fcont);
            values((i-1)*6+j,:)=[dims(i) ratios(j) mean(Fcont) mean(Ffixed) losses(j,i)];
        end
    end
    summary=array2table(values,'VariableNames',{'M','mu_ratio','mean_F_cont','mean_F_fixed','loss_pct'});
    rows=cell(6,1);
    for j=1:6
        rows{j}=['$' labels{j} '$' sprintf(' & %.2f',losses(j,:)) '\\'];
    end
end

function [summary,rows]=sdr_summary(data)
    archived=load(fullfile(data,'sdr_tuaa_softmin_small.mat'),'summary');
    a=sortrows(archived.summary,{'M','K'});
    dims=[2;4;8];
    assert(isequal(a.M,repelem(dims,3)) && isequal(a.K,repmat(dims,3,1)) && all(a.SDR_Gain>0));
    % Table 6, Sec. 4.2. Delta_SDR uses the two displayed means.
    % Keep the full-precision gap as a separate output column.
    meanSDR=a.SDR_Gain; meanF=a.Softmin_Gain;
    gap=100*(1-meanF./meanSDR);
    printed=round(100*(1-round(meanF,4)./round(meanSDR,4)),2);
    saved=load(fullfile(data,'replay_sdr.mat'),'F');
    assert(isequal(size(saved.F),[1000 9]));
    summary=table(a.M,a.K,a.SDR_RankIndicator,meanSDR,a.TimeSDR_s,meanF,a.TimeSoftmin_s, ...
        printed,gap,round(gap,2),mean(saved.F,1)','VariableNames', ...
        {'M','K','RI','SDR','SDR_s','Softmin','Softmin_s','delta_R3_pct', ...
         'delta_full_pct','delta_full_2dp_pct','replay_Softmin'});
    rows=cell(9,1);
    for j=1:9
        rows{j}=[sprintf('%d & %d & %.4f & %.4f & %.4f & %.4f & %.2f & %.4f', ...
            a.M(j),a.K(j),a.SDR_RankIndicator(j),meanSDR(j),a.TimeSDR_s(j),meanF(j),printed(j),a.TimeSoftmin_s(j)) '\\'];
    end
end

function [summary,rows]=timing_summary(folder)
    % Table 7, Sec. 4.3. Each profile denotes N_s/S/I_max.
    % Axes are (M,K), channel, repetition, profile. Times are in seconds.
    pairs=[8 22 36]; profiles=[1 2 4 6]; dims=[4 16 64];
    methods=["5/11/50";"1/11/50";"1/6/10";"LPA-SD"];
    labels={'Softmin (ref.)','Softmin, SVD','Softmin, short','LPA-SD'};
    times=zeros(12,3); gains=zeros(12,1);
    for s=1:3
        a=load(fullfile(folder,sprintf('session_%d.mat',s)),'timings');
        assert(isequal(size(a.timings),[36 100 2 6]));
        for i=1:3
            x=a.timings(pairs(i),:,:,profiles);
            assert(all(x>0,'all'));
            times((i-1)*4+(1:4),s)=1000*reshape(mean(x,[2 3]),4,1);
        end
    end
    for i=1:3
        a=load(fullfile(folder,sprintf('fixture_%02d.mat',pairs(i))),'M','K','gains');
        assert(a.M==dims(i) && a.K==dims(i) && isequal(size(a.gains),[100 6]));
        gains((i-1)*4+(1:4))=mean(a.gains(:,profiles),1)';
    end
    % Report the sample SD across the three session means.
    summary=table(repelem(dims',4),repmat(methods,3,1),gains,times(:,1),times(:,2), ...
        times(:,3),mean(times,2),std(times,0,2),'VariableNames', ...
        {'M','method','F','session1_ms','session2_ms','session3_ms','mean_ms','sd_ms'});
    rows=cell(12,1);
    for j=1:12
        k=mod(j-1,4)+1;
        prefix=''; profile=char(methods(k));
        if k==1
            prefix=int2str(summary.M(j));
            if j>1, prefix=['\midrule' newline int2str(summary.M(j))]; end
        elseif k==4
            profile='1/--/150';
        end
        sd=summary.sd_ms(j);
        if sd>0 && sd<.01, spread=scientific(sd); else, spread=sprintf('%.2f',sd); end
        rows{j}=[sprintf('%s & %s & %s & %.2f & $%.2f',prefix,labels{k},profile,gains(j), ...
            summary.mean_ms(j)) ' \pm ' spread '$\\'];
    end
end

function [summary,rows]=row_space_summary(folder)
    % Table 8, Algorithm 2. Compare F after recovery by Eq. (25).
    % Speedup is the ratio of mean durations across all paired runs.
    a=load(fullfile(folder,'quality.mat'),'pairs','methods','originalGain');
    assert(isequal(size(a.pairs),[15 2]) && isequal(a.methods,{'full','reduced'}));
    assert(isequal(size(a.originalGain),[100 2 15]) && ...
        all(isfinite(a.originalGain) & a.originalGain>0,'all'),'Invalid T8 gains');
    % Axes: channel, implementation (full/reduced), repetition, dimension pair.
    times=zeros(15,2,3);
    for s=1:3
        z=load(fullfile(folder,sprintf('session_%d.mat',s)),'times');
        assert(isequal(size(z.times),[100 2 2 15]) && all(z.times>0,'all'));
        times(:,:,s)=reshape(mean(z.times,[1 3]),2,15)';
    end
    t=mean(times,3);
    dims=[2 4 8 16 32 64]; values=zeros(15,7);
    cells=repmat({'---'},5,5); pair=0;
    for i=2:6
        for j=1:i-1
            pair=pair+1; m=dims(i); k=dims(j);
            assert(isequal(a.pairs(pair,:),[m k]),'T8 gain and timing grids must match');
            fullF=a.originalGain(:,1,pair); reducedF=a.originalGain(:,2,pair);
            speedup=t(pair,1)/t(pair,2);
            values(pair,:)=[m k t(pair,:) speedup mean(reducedF)-mean(fullF) ...
                max(abs(reducedF-fullF)./fullF)];
            cells{i-1,j}=sprintf('%.2f',speedup);
        end
    end
    summary=array2table(values,'VariableNames', ...
        {'M','K','full_s','reduced_s','speedup','delta_F','max_abs_relative'});
    rows=cell(5,1);
    for i=1:5
        rows{i}=[int2str(dims(i+1)) ' & ' strjoin(cells(i,:),' & ') '\\'];
    end
end
