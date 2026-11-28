function DA_6ka_4Models_500()

global MPIESM_prior_num
global AWIESM_prior_num
global iCESM_prior_num

addpath(genpath('/public1/home/sch11024/shao/code'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数
addpath(genpath('/public1/home/sch11024/shao/PDA/MPIESM'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数
addpath(genpath('/public1/home/sch11024/shao/PDA/AWIESM'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数
addpath(genpath('/public1/home/sch11024/shao/PDA/HadCM'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数
addpath(genpath('/public1/home/sch11024/shao/PDA/iCESM'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数
addpath(genpath('/public1/home/sch11024/shao/PDA/proxy_data'));%%把当前文件夹以及其下的子文件夹，添加到搜索路径中，以直接调用其中的函数

%%%%% 导入所有模式先验 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ens = ensemble('DA_iCESM_6ka_Veg.ens');
ens_MPIESM = ensemble('DA_MPIESM_6ka.ens'); %% 加载已存在的ensemble
ens_AWIESM = ensemble('DA_AWIESM_6ka.ens'); %% 加载已存在的ensemble
ens_iCESM_ctl = ensemble('DA_iCESM_6ka_ctl.ens'); %% 加载已存在的ensemble
ens_iCESM_Veg = ensemble('DA_iCESM_6ka_Veg.ens'); %% 加载已存在的ensemble

M_MPIESM = ens_MPIESM.load;  %%% 50列
M_AWIESM = ens_AWIESM.load;  %%% 10列
M_AWIESM = [M_AWIESM,M_AWIESM]; %%%复制为20列
M_iCESM_ctl = ens_iCESM_ctl.load;  %%% 40列
M_iCESM_Veg = ens_iCESM_Veg.load;  %%% 90列
%%%%% 导入所有模式先验 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%% 导入所有记录信息 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
load('proxydata_6ka_single','lats','lons','eles','proxy_types','proxy_values','proxy_values_6000','cleans','omegas','phs'); %% 共260个，全部能够同化

months = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]'; %% 必须是列向量

lats = lats';
lons = lons';

nProxy = length(lats);

% We'll initialize some new ukPSMs, and store them in a cell aary
F = cell(nProxy,1);
for s = 1:nProxy
    
    if strcmp(proxy_types(s),'tex86')
        F{s} = TEX86PSM( lats(s), lons(s) );
        F{s}.getStateIndices( ens.metadata, "tos_ann");
    end       
    
    if strcmp(proxy_types(s),'uk37')
        F{s} = ukPSM( lats(s), lons(s) );
        F{s}.getStateIndices( ens.metadata, "tos_mon", months);
    end
    
    if strcmp(proxy_types(s),'d18o_pachyderma')
        F{s} = deloPSM( lats(s), lons(s),'pachy'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","d18Ow_ann",months);
    end
    
    if strcmp(proxy_types(s),'d18o_ruber')
        F{s} = deloPSM( lats(s), lons(s),'ruber'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","d18Ow_ann",months);
    end
    
    if strcmp(proxy_types(s),'d18o_sacculifer')
        F{s} = deloPSM( lats(s), lons(s),'sacculifer'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","d18Ow_ann",months);
    end
    
    if strcmp(proxy_types(s),'d18o_bulloides')
        F{s} = deloPSM( lats(s), lons(s),'bulloides'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","d18Ow_ann",months);
    end
    
    if strcmp(proxy_types(s),'mgca_pachyderma')
        F{s} = mgcaPSM( lats(s), lons(s), phs(s), omegas(s), cleans(s),'pachy' ); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","sos_mon",months);
    end    
    
    if strcmp(proxy_types(s),'mgca_ruber')
        F{s} = mgcaPSM( lats(s), lons(s), phs(s), omegas(s), cleans(s),'ruber'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","sos_mon",months);
    end 
    
    if strcmp(proxy_types(s),'mgca_sacculifer')
        F{s} = mgcaPSM( lats(s), lons(s), phs(s), omegas(s), cleans(s),'sacculifer'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","sos_mon",months);
    end 
    
    if strcmp(proxy_types(s),'mgca_bulloides')
        F{s} = mgcaPSM( lats(s), lons(s), phs(s), omegas(s), cleans(s),'bulloides'); %SpeciesNames = {'bulloides','ruber','incompta','pachy','sacculifer','all','all_sea'};
        F{s}.getStateIndices( ens.metadata, "tos_mon","sos_mon",months);
    end   
    
end
%%%%% 导入所有记录信息 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%% 500次蒙特卡洛试验 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Am_PREC_mon_500 = [];
Am_PREC_ann_500 = [];
Am_TREFHT_mon_500 = [];
Am_TREFHT_ann_500 = [];
Am_tos_mon_500 = [];
Am_tos_ann_500 = [];
Am_d18Op_mon_500 = [];
Am_d18Op_ann_500 = [];

for i = 1:1:500
    i
    rng('shuffle','v5uniform');
    
    %%%%% 随机选prior %%%%%
    ind_MPIESM = randperm(50,20);
    M_MPIESM_sub = M_MPIESM(:,ind_MPIESM); %%%随机选出20列
    
    M_AWIESM_sub = M_AWIESM; %%%选出20列
    
    ind_ctl = randperm(40,20);
    M_iCESM_ctl_sub = M_iCESM_ctl(:,ind_ctl); %%%随机选出20列
    
    ind_Veg = randperm(90,20);
    M_iCESM_Veg_sub = M_iCESM_Veg(:,ind_Veg); %%%随机选出20列

    M1 = [M_MPIESM_sub,M_AWIESM_sub,M_iCESM_ctl_sub,M_iCESM_Veg_sub]; %%% 共80列
    ind_prior = randperm(80,64);
    ind_prior = sort(ind_prior);
    M1 = M1(:,ind_prior);
    
    MPIESM_prior_num = length(ind_prior(ind_prior>=1&ind_prior<21));
    AWIESM_prior_num = length(ind_prior(ind_prior>=21&ind_prior<41));
    iCESM_prior_num = length(ind_prior(ind_prior>=41&ind_prior<81));
    %%%%% 随机选prior %%%%%

    %%%%% 随机选记录 %%%%%
    ind_in = randperm(260,208);
    F_in = F(ind_in);
    D1 = proxy_values';
    D1 = D1(ind_in);
    R = nan;

    kf = kalmanFilter(M1, D1, R, F_in);

    [w, yloc] = dash.spatialLocalization( [lats(ind_in), lons(ind_in)], ens.metadata, 24000);
    kf.settings( 'localize', {w, yloc} );
    kf.settings('returnDevs', true );
    kf.settings('append', true );

    output = kf.run;


    Am_PREC_mon = dash.regrid( output.Amean, 'PREC_mon', ens.metadata,true );
    Am_PREC_mon = squeeze(Am_PREC_mon);   %% 361×181×12 下同
    Am_PREC_ann = dash.regrid( output.Amean, 'PREC_ann', ens.metadata,true );   %% 361×181 下同
    Am_TREFHT_mon = dash.regrid( output.Amean, 'TREFHT_mon', ens.metadata,true );
    Am_TREFHT_mon = squeeze(Am_TREFHT_mon);
    Am_TREFHT_ann = dash.regrid( output.Amean, 'TREFHT_ann', ens.metadata,true );
    Am_tos_mon = dash.regrid( output.Amean, 'tos_mon', ens.metadata,true );
    Am_tos_mon = squeeze(Am_tos_mon);
    Am_tos_ann = dash.regrid( output.Amean, 'tos_ann', ens.metadata,true );
    Am_d18Op_mon = dash.regrid( output.Amean, 'd18Op_mon', ens.metadata,true );
    Am_d18Op_mon = squeeze(Am_d18Op_mon);
    Am_d18Op_ann = dash.regrid( output.Amean, 'd18Op_ann', ens.metadata,true );

    Am_PREC_mon_500 = cat(4,Am_PREC_mon_500,Am_PREC_mon);
    Am_PREC_ann_500 = cat(3,Am_PREC_ann_500,Am_PREC_ann);
    Am_TREFHT_mon_500 = cat(4,Am_TREFHT_mon_500,Am_TREFHT_mon);
    Am_TREFHT_ann_500 = cat(3,Am_TREFHT_ann_500,Am_TREFHT_ann);
    Am_tos_mon_500 = cat(4,Am_tos_mon_500,Am_tos_mon);
    Am_tos_ann_500 = cat(3,Am_tos_ann_500,Am_tos_ann);
    Am_d18Op_mon_500 = cat(4,Am_d18Op_mon_500,Am_d18Op_mon);
    Am_d18Op_ann_500 = cat(3,Am_d18Op_ann_500,Am_d18Op_ann);

end
%%%%% 500次蒙特卡洛试验 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Am_PREC_mon_6ka_4Models_500 = Am_PREC_mon_500;
Am_PREC_ann_6ka_4Models_500 = Am_PREC_ann_500;
Am_TREFHT_mon_6ka_4Models_500 = Am_TREFHT_mon_500;
Am_TREFHT_ann_6ka_4Models_500 = Am_TREFHT_ann_500;
Am_tos_mon_6ka_4Models_500 = Am_tos_mon_500;
Am_tos_ann_6ka_4Models_500 = Am_tos_ann_500;
Am_d18Op_mon_6ka_4Models_500 = Am_d18Op_mon_500;
Am_d18Op_ann_6ka_4Models_500 = Am_d18Op_ann_500;

save('DA_6ka_3Models_result_500','Am_PREC_mon_6ka_4Models_500','Am_PREC_ann_6ka_4Models_500','Am_TREFHT_mon_6ka_4Models_500','Am_TREFHT_ann_6ka_4Models_500','Am_tos_mon_6ka_4Models_500','Am_tos_ann_6ka_4Models_500','Am_d18Op_mon_6ka_4Models_500','Am_d18Op_ann_6ka_4Models_500','-v7.3'); 

end