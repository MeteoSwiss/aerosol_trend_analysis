ZEP_st.name='ZEP'; 
ZEP_st.lat=78.91;
ZEP_st.lon=11.89;
ZEP_st.alt=475;
ZEP_st.env='P';
ZEP_st.footp='P';
%%

ZEP_rd=read_ebas_merged_STN('C:\github_trend\raw_data\ZEP\merged_Zeppelin mountain_V3.nc', ZEP_st.name); %[output:1143d6ff]

names_rd=fieldnames(ZEP_rd);

% ZEP_rdx=read_betsy('zep_2002_2017',ZEP_st.name);
% %with all digit (long
% ZEP_rd=read_betsy('zep_2002_2017_longformat',ZEP_st.name);
% %problem NAN
% ZEP_rd.Ba5_A11(ZEP_rd.Ba5_A11>40)=NaN;
% ZEP_rd.Ba6_A11(ZEP_rd.Ba6_A11>40)=NaN;
% ZEP_rd.Ba7_A11(ZEP_rd.Ba7_A11>40)=NaN;
%%
%load data from Betsy
ZEP_rd2=zep_neph_abs1w_DHR2024; 
names_rd2=fieldnames(ZEP_rd2);
for i=1:numel(names_rd2)-3
    
    ZEP_rd2.(names_rd2{i})(ZEP_rd2.(names_rd2{i})>9999)=NaN;
end
ZEP_rd2.Properties.DimensionNames{1}='Time';
plotFigControl(ZEP_rd2,ZEP_st.name); %[output:0a915006] %[output:51030f2c]
ZEP_rd2_d=retime(ZEP_rd2,'daily',@nanmedian);
%%
datevec(ZEP_rd.Time(1)) % begin in 2002 %[output:82d80f6a]
datevec(ZEP_rd.Time(end)) % end in 2025 %[output:71f2ee01]
prctile(ZEP_rd.U370_S,[5 50 95]) % < 30%, ok %[output:415cd135]

plotFigControl(ZEP_rd,ZEP_st.name); %[output:2079f899] %[output:889dbd3c] %[output:156ae92f] %[output:88e5f8f9] %[output:8ff44670] %[output:41734b31] %[output:24b3466e] %[output:1b67e957]
%%
% take Bs from rd2 (Betsy, any one since I don't understand the difference)
%%
% BP detection for scat coef and backscat

names_sc={'BsG_S11', 'BsG_S12', 'BsG_S13'};
break_ZEP_scat_BP=change_point_analysis_Def(ZEP_rd2_d,names_sc,0.05,'ZEP','scattering'); %[output:70b186d2] %[output:68b42fb9] %[output:3ada3286] %[output:89e2f9bf]
T_ZEP_scat_BP=make_table_breakpoints_def(break_ZEP_scat_BP);

names_bsc={ 'BbsG_S12', 'BbsG_S13'};
break_ZEP_bscat_BP=change_point_analysis_Def(ZEP_rd2_d,names_bsc,0.05,'ZEP','Backscattering'); %[output:8f8506a0] %[output:461714e6] %[output:91d850ad] %[output:46584585]
T_ZEP_bscat_BP=make_table_breakpoints_def(break_ZEP_bscat_BP); %[output:85743350] %[output:831dadec] %[output:7e65cdef] %[output:92a15062] %[output:1dc3897b]
%%
% BP detection for abs
names_abs={'abs637_merge'};
break_ZEP_abs_BP=change_point_analysis_Def(ZEP_rd2,names_abs,0.05,'ZEP','Absorption'); %[output:36041524] %[output:0711ffbc]
T_ZEP_abs_BP=make_table_breakpoints_def(break_ZEP_abs_BP);
%%
lambdaSC=[450;550;700];
lambdaAE=637;
% % lambdaAE7=[370 470 520 590 660 880 950];
ZEP_cal=compute_exp_SSA(ZEP_rd,lambdaSC, lambdaAE);
plotFigControl_cal(ZEP_cal, ZEP_st.name);
%%
% BP detection for expS, Backscat fraction, expA and SSA

names_exps={'expS_bg0', 'expS_br0', 'expS_gr0'};
break_ZEP_exps_BP=change_point_analysis_Def(ZEP_cal,names_exps,0.05,'ZEP','scattering exp');
T_ZEP_exps_BP=make_table_breakpoints_def(break_ZEP_exps_BP);

names_BbF={'BbsFG'};
break_ZEP_BbF_BP=change_point_analysis_Def(ZEP_cal,names_BbF,0.05,'ZEP','backscat fraction');
T_ZEP_BbF_BP=make_table_breakpoints_def(break_ZEP_BbF_BP);

names_SSA={'SSA011'};
break_ZEP_SSA_BP=change_point_analysis_Def(ZEP_cal,names_SSA,0.05,'ZEP','SSA');
T_ZEP_SSA_BP=make_table_breakpoints_def(break_ZEP_SSA_BP);
%%
% % % %read neph from Dominic (Paul)
% % % scat=table2timetable(NepdataZEP);
% % % %problem: low data were probably deleted: not usable for me in this shape.
% % % scat2=table2timetable(dfweightsnodetectionlimit);
% % % scat2_d=retime(scat2,'daily',@nanmedian);
%%
% % % datevec(ZEP_rd.Time(1))
% % % datevec(ZEP_rd.Time(end))
% % % prctile(ZEP_rd.U_S11,[5 50 95])
% % % plotFigControl(ZEP_rd,ZEP_st.name);
% % % plot(scat2.VarName1, scat2.scat450,'.b');
% % % plot(scat2.VarName1, scat2.scat550,'.r');
% % % plot(scat2_d.VarName1, scat2_d.scat550,'.r');
% % % figure;
% % % plot(ZEP_rd.Time,ZEP_rd.Ba3_A11./ZEP_rd.BaG_A12);
% % % ind=ZEP_rd.Ba3_A11>0.09;
% % % hold on;
% % % plot(ZEP_rd.Time(ind),ZEP_rd.Ba3_A11(ind)./ZEP_rd.BaG_A12(ind),'.r');
% % % figure;
% % % plot(ZEP_rd.Ba3_A11(ind& ZEP_rd.Time>datetime('2007-01-01')),ZEP_rd.BaG_A12(ind& ZEP_rd.Time>datetime('2007-01-01')),'.');
% % % figure;
% % % plot(ZEP_rd.Time,ZEP_rd.Ba3_A11-ZEP_rd.BaG_A12,'.');
% % % 
% % % %linear fit of the ratio after 2007 gives a slope=1.2*x+0.53
% % % med_ratio=nanmedian(ZEP_rd.Ba3_A11(ind& ZEP_rd.Time>datetime('2007-01-01'))./ZEP_rd.BaG_A12(ind& ZEP_rd.Time>datetime('2007-01-01')))
% % % med_sub=nanmedian(ZEP_rd.Ba3_A11(ind& ZEP_rd.Time>datetime('2007-01-01'))-ZEP_rd.BaG_A12(ind& ZEP_rd.Time>datetime('2007-01-01')))
%%
% % % %it means tath A11 is lower than A12
% % % med_ratio2=nanmedian((ZEP_rd.Ba3_A11(ind& ZEP_rd.Time>datetime('2007-01-01'))+0.075)./ZEP_rd.BaG_A12(ind& ZEP_rd.Time>datetime('2007-01-01')))
% % % %result==1.000 !
% % % mean_ratio2=nanmean((ZEP_rd.Ba3_A11(ind& ZEP_rd.Time>datetime('2007-01-01'))+0.075)./ZEP_rd.BaG_A12(ind& ZEP_rd.Time>datetime('2007-01-01')))
% % % %test on figure with abs
% % % hold on;
% % % plot(ZEP_rd.Time,ZEP_rd.BaG_A12-0.075,'.r','MarkerSize',10);
% % % 
% % % % this leads to too low A12. Test with difference of all data
% % % med_sub_all=nanmedian(ZEP_rd.Ba3_A11( ZEP_rd.Time>datetime('2007-01-01'))-ZEP_rd.BaG_A12( ZEP_rd.Time>datetime('2007-01-01')))
% % % med_ratio3=nanmedian((ZEP_rd.Ba3_A11(ZEP_rd.Time>datetime('2007-01-01'))+0.035)./ZEP_rd.BaG_A12(ZEP_rd.Time>datetime('2007-01-01')))
% % % 
% % % plot(ZEP_rd.Time,ZEP_rd.BaG_A12-0.035,'.g','MarkerSize',10);
% % % %NOT POSSIBLE TO HOMOGENISE EASILY, TAKE JUST AE31
%%
% % % AE_x=table2timetable(zeppelin1hMartine);
% % % AE_x=AE_x(3:end,:);
% % % AE_x.Abs370(AE_x.Abs370>99999)=NaN;
% % % AE_x.Abs470(AE_x.Abs470>99999)=NaN;
% % % AE_x.Abs520(AE_x.Abs520>99999)=NaN;
% % % AE_x.Abs590(AE_x.Abs590>99999)=NaN;
% % % AE_x.Abs660(AE_x.Abs660>99999)=NaN;
% % % AE_x.Abs880(AE_x.Abs880>99999)=NaN;
% % % AE_x.Abs950(AE_x.Abs950>99999)=NaN;
% % % 
% % % AE_x_d=retime(AE_x,'daily',@nanmedian);
%%
% % % %add dominic scat to ZEP_rd
% % % namesD=fieldnames(scat2_d);
% % % c= startsWith(namesD,["AE";"w";"n"]);
% % % ND=namesD(c);
% % % 
% % % scatD_totake=scat2_d;
% % % for i=1:length(ND)
% % %     scatD_totake.(ND{i})=[];
% % % end
%%
% % % %data to take: Dominic + a dataset with Betsy 2013 added
% % % 
% % % ZEP_rd2=outerjoin(ZEP_rd,scatD_totake);
% % % %name correctly Dominic data
% % % ZEP_rd2.BsB_S12=ZEP_rd2.scat450;
% % % ZEP_rd2.scat450=[];
% % % ZEP_rd2.BsG_S12=ZEP_rd2.scat550;
% % % ZEP_rd2.scat550=[];
% % % ZEP_rd2.BsR_S12=ZEP_rd2.scat700;
% % % ZEP_rd2.scat700=[];
% % % 
% % % ZEP_rd2.BbsB_S12=ZEP_rd2.bscat450;
% % % ZEP_rd2.bscat450=[];
% % % ZEP_rd2.BbsG_S12=ZEP_rd2.bscat550;
% % % ZEP_rd2.bscat550=[];
% % % ZEP_rd2.BbsR_S12=ZEP_rd2.bscat700;
% % % ZEP_rd2.bscat700=[];
% % % 
% % % %one serie with Betsy 2013
% % % %decalage d'une heure entre les 2 sets de données
% % % PP1=timerange('2013-02-23','2013-09-19');
% % % PP2=timerange('2013-02-22','2013-09-18');
% % % ZEP_rd2.BsG_S13=ZEP_rd2.BsG_S12;
% % % ZEP_rd2.BsG_S13(PP2)=ZEP_rd2.BsG_S11(PP1);
% % % ZEP_rd2.BbsG_S13=ZEP_rd2.BbsG_S12;
% % % ZEP_rd2.BbsG_S13(PP2)=ZEP_rd2.BbsG_S11(PP1);
% % % 
% % % ZEP_rd2.BsB_S13=ZEP_rd2.BsB_S12;
% % % ZEP_rd2.BsB_S13(PP2)=ZEP_rd2.BsB_S11(PP1);
% % % ZEP_rd2.BbsB_S13=ZEP_rd2.BbsB_S12;
% % % ZEP_rd2.BbsB_S13(PP2)=ZEP_rd2.BbsB_S11(PP1);
% % % 
% % % ZEP_rd2.BsR_S13=ZEP_rd2.BsR_S12;
% % % ZEP_rd2.BsR_S13(PP2)=ZEP_rd2.BsR_S11(PP1);
% % % ZEP_rd2.BbsR_S13=ZEP_rd2.BbsR_S12;
% % % ZEP_rd2.BbsR_S13(PP2)=ZEP_rd2.BbsR_S11(PP1);
% % % %idem pour 2010, but backscattering is not good
% % % PP3=timerange('2010-01-02','2010-03-30');
% % % PP4=timerange('2010-01-01','2010-03-29');
% % % ZEP_rd2.BsG_S13(PP4)=ZEP_rd2.BsG_S11(PP3);
% % % ZEP_rd2.BsB_S13(PP4)=ZEP_rd2.BsB_S11(PP3)
% % % ZEP_rd2.BsR_S13(PP4)=ZEP_rd2.BsR_S11(PP3)
% % % 
% % % % only AE31 data but data > 40 to be invalidated (only 660-950 nm, false
% % % % NAN)
% % % names2=fieldnames(ZEP_rd2);
% % % c2=endsWith(names2,'A11')
% % % N2=names2(c2);
% % % for i=1:length(N2)
% % %     ZEP_rd2.(N2{i})(ZEP_rd2.(N2{i})>45)=NaN;
% % % end
%%
% % % %put the 2011-2012 DATA FROM kOSTAS
% % % p12=timerange('2011-01-01','2013-01-01');
% % % ZEP_rd2.Ba1_A11(p12)=AE_x_d.Abs370;
% % % ZEP_rd2.Ba2_A11(p12)=AE_x_d.Abs470;
% % % ZEP_rd2.Ba3_A11(p12)=AE_x_d.Abs520;
% % % ZEP_rd2.Ba4_A11(p12)=AE_x_d.Abs590;
% % % ZEP_rd2.Ba5_A11(p12)=AE_x_d.Abs660;
% % % ZEP_rd2.Ba6_A11(p12)=AE_x_d.Abs880;
% % % ZEP_rd2.Ba7_A11(p12)=AE_x_d.Abs950;
% % % 
% % % plotFigControl(ZEP_rd2,ZEP_st.name);
%%
% % % lambdaSC=[450;550;700]*ones(1,4);
% % % lambdaAE=[467;530;660]*ones(1,4);
% % % lambdaAE7=[370 470 520 590 660 880 950];
% % % ZEP_cal=compute_exp_SSA(ZEP_rd2,lambdaSC, lambdaAE);
% % % ZEP_cal.SSAG_all=ZEP_rd2.BsG_S13./(ZEP_rd2.BsG_S13+ZEP_rd2.Ba3_A11);
% % % ZEP_cal.SSAG_D=ZEP_rd2.BsG_S12./(ZEP_rd2.BsG_S12+ZEP_rd2.Ba3_A11);
% % % ZEP_cal.BbsFG_all=ZEP_rd2.BbsG_S13./ZEP_rd2.BsG_S13;
% % % 
% % % ZEP_cal.expS_bg=real(-log(ZEP_rd2.BsB_S13./ZEP_rd2.BsG_S13)/log(lambdaSC(1)/lambdaSC(2)));
% % % ZEP_cal.expS_br=real(-log(ZEP_rd2.BsB_S13./ZEP_rd2.BsR_S13)/log(lambdaSC(1)/lambdaSC(2)));
% % % ZEP_cal.expS_gr=real(-log(ZEP_rd2.BsG_S13./ZEP_rd2.BsR_S13)/log(lambdaSC(1)/lambdaSC(2)));
% % % 
% % % plotFigControl_cal(ZEP_cal, ZEP_st.name);
%%
% % ZEP_cal3=compute_exp_SSA(ZEP_rd2,lambdaSC, lambdaAE);
% % plotFigControl_cal(ZEP_cal3, ZEP_st.name);
%%
ZEP_tr=ZEP_rd2; 
ZEP_tr.y=year(ZEP_tr.Time);
% ABS begin at the beginning of a year: 2005 end in 2017
% if Betsy scat: no trend
% if Dominic scat: could begin in 2001, but there is hole in 2002 + calibration problem in 2003 
% --> begin in 2005 to be secure), end in 2016
P=timerange('2005-01-01','2018-01-01');
ZEP_tr=ZEP_tr(P,:);

% problem with U> 290, don't use U and dry
% %use only AE31 
names=fieldnames(ZEP_tr);
c= startsWith(names,["X";"BaG_A12";"U";"P_";"T_"]) | endsWith(names,'dry');
N=names(c);
for i=1:length(N)
    ZEP_tr.(N{i})=[];
end
%use Dominic data
ZEP_tr.BsB_S11=[];
ZEP_tr.BsG_S11=[];
ZEP_tr.BsR_S11=[];
ZEP_tr.BbsB_S11=[];
ZEP_tr.BbsG_S11=[];
ZEP_tr.BbsR_S11=[];
% try to use dominic + ebas in 2013 and 2010
ZEP_tr.BsB_S12=[];
ZEP_tr.BsG_S12=[];
ZEP_tr.BsR_S12=[];
ZEP_tr.BbsB_S12=[];
ZEP_tr.BbsG_S12=[];
ZEP_tr.BbsR_S12=[];

%use AE31 and not PSAP:
%ZEP_tr.BaG_A12=[];

ZEP_cal2=compute_exp_SSA(ZEP_tr,lambdaSC, lambdaAE);
ZEP_cal2.SSAG_all=ZEP_tr.BsG_S13./(ZEP_tr.BsG_S13+ZEP_tr.Ba3_A11);
%ZEP_cal2.SSAG_D=ZEP_tr.BsG_S12./(ZEP_tr.BsG_S12+ZEP_tr.Ba3_A11);
ZEP_cal2.BbsFG_all=ZEP_tr.BbsG_S13./ZEP_tr.BsG_S13;

ZEP_cal2.expS_bg=real(-log(ZEP_tr.BsB_S13./ZEP_tr.BsG_S13)/log(lambdaSC(1)/lambdaSC(2)));
ZEP_cal2.expS_br=real(-log(ZEP_tr.BsB_S13./ZEP_tr.BsR_S13)/log(lambdaSC(1)/lambdaSC(2)));
ZEP_cal2.expS_gr=real(-log(ZEP_tr.BsG_S13./ZEP_tr.BsR_S13)/log(lambdaSC(1)/lambdaSC(2)));

ZEP_tr=outerjoin(ZEP_tr, ZEP_cal2);
%compute trend only on Ba3 and fit

ZEP_tr.Ba1_A11=[];
ZEP_tr.Ba2_A11=[];
ZEP_tr.Ba4_A11=[];
ZEP_tr.Ba5_A11=[];
ZEP_tr.Ba6_A11=[];
ZEP_tr.Ba7_A11=[];

ZEP_tr.expA_bg=[];
ZEP_tr.expA_br=[];
ZEP_tr.expA_gr=[];

%compute trend on G and expS_bg:
ZEP_tr.BsB_S13=[];
ZEP_tr.BsR_S13=[];
ZEP_tr.BbsB_S13=[];
ZEP_tr.BbsR_S13=[];

ZEP_tr.expS_br=[];
ZEP_tr.expS_gr=[];
%%
[ZEP_result_MK,ZEP_result_LMSlog,ZEP_result_LMSlin]=all_trend_STN(ZEP_tr,ZEP_st);

writetable(ZEP_result_MK,'ZEP_res_MK.txt'); %, 'delimiter',',' )
writetable(ZEP_result_LMSlog,'ZEP_res_LMSlog.txt'); 
writetable(ZEP_result_LMSlin,'ZEP_res_LMSlin.txt'); 
plot_10y_in_two(ZEP_result_MK, ZEP_st,'y');
%%


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":21.6}
%---
%[output:1143d6ff]
%   data: {"dataType":"warning","outputData":{"text":"Warning: there is a lot of days with less than 50% data coverage"}}
%---
%[output:0a915006]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAqlJREFUaEPtmT2vMUEUx88ttUpRaNRK4jsQCYnQIAqlwms0osCSaHQK0RGFyifQCKVaoxAdrXJvzuQ5N2Ozdib2uo+xJpFc9rL7O6\/\/OfOl67oODlxfsuDX6xXq9TqkUikIhULKm0oK\/HK5QD6fh91uB9Pp1Bng6OnhcAiJRALK5TLUajVngFNMk9c\/4P8scjweYbFYQDweB6\/Xq0zuS+U40tzz+GazgXQ6rVzuf8BFMepYj98zjLKhfj6fderRkUgENE0Dl8t1w9nr9WA0GrHPPB4PTCYT8Pv97L2y4Jqm6T6fD6LRqKkyEyk2ZcFjsZhOvXk+n8PhcGAihe\/fpVIJGo3Gj5f5cFAWPJvN6gSF4Ov1+ibcCYxgC4XCjWHeFpz3LoV9OByGZDKpdo6LQt1YzbHQ4aJ0UNbjouKGYKvVioGa9XJlwfl2RvmLgK1WC5rNJrjdbuDb2dvkuOwg4u0EzAfcQqzzLa3b7f5UdKWVm8jjmO8kYBC00+nAYDBguf\/W4OhtLG7j8ZhpeOPAkaKhWCxCMBgUbfL+9DoORu4NR4T7cQSbzWZMzeFCcF7A4ASmUqnAdrv9UyiZm6Ez8GW2bIPjjyI8vl5t2fa4Vai\/Gqzs8wg9Lipusjd6tf8TgvOVG\/92zIHCq3nqt55HyuMiuYrXjcJG9IC0xV0ulxAIBFi7JG1A393v95DL5eB0OrGPjPsE2XuYnfc9DG439\/lpDxZPHH\/RHp+A+FZqnAOKoEXnfQ+Di4SN1YMZBxr3AM1GYSJgvC5z3mcL3ErYyIBTCPJGpHDnUwF\/yzjdlTGA1Xnfy4IbwcyMI4J\/GvijwkY21HkwLHTVahX6\/b7ptNfMCE8Bf3ZxQ+O0223IZDIM1GwC\/F88blfY8DnMn+AgIC6s8Hw7++0c\/wYSkvewW8NjWQAAAABJRU5ErkJggg==","height":112,"width":186}}
%---
%[output:51030f2c]
%   data: {"dataType":"error","outputData":{"errorType":"runtime","text":"Error using <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('tabular\/dotReference', 'C:\\Program Files\\MATLAB\\R2025b\\toolbox\\matlab\\datatypes\\tabular\\@tabular\\dotReference.m', 231)\" style=\"font-weight:bold\"> . <\/a> (<a href=\"matlab: opentoline('C:\\Program Files\\MATLAB\\R2025b\\toolbox\\matlab\\datatypes\\tabular\\@tabular\\dotReference.m',231,0)\">line 231<\/a>)\nUnrecognized timetable variable name 'Time'. If you intended to access the row times, use 'datestring' for this timetable instead.\n\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('plotFigControl>plotAllTS', 'C:\\github_trend\\other_matlab_function\\plotFigControl.m', 114)\" style=\"font-weight:bold\">plotFigControl>plotAllTS<\/a> (<a href=\"matlab: opentoline('C:\\github_trend\\other_matlab_function\\plotFigControl.m',114,0)\">line 114<\/a>)\n                        plot(data.Time, data.(namesBsx{j}),'.','DisplayName',namesBsx{j},'MarkerSize',10);\n                        ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('plotFigControl', 'C:\\github_trend\\other_matlab_function\\plotFigControl.m', 20)\" style=\"font-weight:bold\">plotFigControl<\/a> (<a href=\"matlab: opentoline('C:\\github_trend\\other_matlab_function\\plotFigControl.m',20,0)\">line 20<\/a>)\nplotAllTS(station_datD,namesBs,CBs, STN);\n^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^"}}
%---
%[output:82d80f6a]
%   data: {"dataType":"matrix","outputData":{"columns":6,"name":"ans","rows":1,"type":"double","value":[["2002","1","1","0","0","0"]]}}
%---
%[output:71f2ee01]
%   data: {"dataType":"matrix","outputData":{"columns":6,"name":"ans","rows":1,"type":"double","value":[["2025","12","31","0","0","0"]]}}
%---
%[output:415cd135]
%   data: {"dataType":"matrix","outputData":{"columns":3,"name":"ans","rows":1,"type":"double","value":[["0.1000","7.3000","17.1000"]]}}
%---
%[output:2079f899]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAjVJREFUaEPtmL9rIlEQx78b5NCAEBUkBItsI6SyOdTCVqy8ShDsxEYQrQXhhANRsBAV8RpbK0E4\/wXBH1xjdYVFOgkWElBiCBKPeVxCLufd7kb2rebewHazb+Yz35kpRtput1vsYfP5HJlMBuPxmL3i9XpRq9XgdDqfX10sFkgkEphMJoqRisUiotEo85tOp4jH45jNZor\/+f1+NBoN2Gw2RV9ykPYBX61WyOfz6Ha7LJgsy2g2m3C73b8F1xvc4XCgUqkgEAiogt4LfLPZoF6vs4\/MarWyiu8Krhc4FToUCiEWi8HlcqmGfjM4TUen00EulwMVgKDL5TKCwSAkSfojgZfgHo8HrVYLdrtdMdGXrR4Oh1EqlWCxWBT\/U+OgudVfQ5tMJhQKBUQikZ3QlMS7AO\/3+0ilUlgul6yw6XSafVSAv9nRg6\/Xa2SzWfR6PTXdxHxoS9MIqN3qT\/\/QZj+YVhfg\/5viqvv7CBw1b\/UjYFKVogBXVaZ35CQUN0LMr9f3mN0\/4sJ8gqRs5pqCYYp\/u3nA5x93z7DJSzNXeMPACZrgn+zT+Qd8uTrlproA51bqX4FetzqpTarzMsMUJ0Babt9vN\/h4ZuI6328+RPBSRc840mAw2OvYqCU5Og9pPRFpeV+LryTLMjdwn8\/HTlSHAM9N8dFohGq1ina7DToFG23clttwOGTXUAFusORCcb0FEK0ulpvePfbv98WM611\/MeNixvXuMTHjOysglpvejXdoy+0nuH\/7oTpxKZAAAAAASUVORK5CYII=","height":112,"width":186}}
%---
%[output:889dbd3c]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAjVJREFUaEPtmL9rIlEQx78b5NCAEBUkBItsI6SyOdTCVqy8ShDsxEYQrQXhhANRsBAV8RpbK0E4\/wXBH1xjdYVFOgkWElBiCBKPeVxCLufd7kb2rebewHazb+Yz35kpRtput1vsYfP5HJlMBuPxmL3i9XpRq9XgdDqfX10sFkgkEphMJoqRisUiotEo85tOp4jH45jNZor\/+f1+NBoN2Gw2RV9ykPYBX61WyOfz6Ha7LJgsy2g2m3C73b8F1xvc4XCgUqkgEAiogt4LfLPZoF6vs4\/MarWyiu8Krhc4FToUCiEWi8HlcqmGfjM4TUen00EulwMVgKDL5TKCwSAkSfojgZfgHo8HrVYLdrtdMdGXrR4Oh1EqlWCxWBT\/U+OgudVfQ5tMJhQKBUQikZ3QlMS7AO\/3+0ilUlgul6yw6XSafVSAv9nRg6\/Xa2SzWfR6PTXdxHxoS9MIqN3qT\/\/QZj+YVhfg\/5viqvv7CBw1b\/UjYFKVogBXVaZ35CQUN0LMr9f3mN0\/4sJ8gqRs5pqCYYp\/u3nA5x93z7DJSzNXeMPACZrgn+zT+Qd8uTrlproA51bqX4FetzqpTarzMsMUJ0Babt9vN\/h4ZuI6328+RPBSRc840mAw2OvYqCU5Og9pPRFpeV+LryTLMjdwn8\/HTlSHAM9N8dFohGq1ina7DToFG23clttwOGTXUAFusORCcb0FEK0ulpvePfbv98WM611\/MeNixvXuMTHjOysglpvejXdoy+0nuH\/7oTpxKZAAAAAASUVORK5CYII=","height":112,"width":186}}
%---
%[output:156ae92f]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAABAxJREFUaEPtmTtIW2EUx\/\/BYLHRlkRiMTg0g1LaQYqgDioiSEDqULBVHLRGWgfRQYWIDomi1aAgvq1o1UFRsDikpHRUfAcpDrq4pEukSiPUtFJQbM8HN0Rz47009yapeiCD8fvuOb\/zuuEcxfn5+TkkkoODA9TW1mJzc5M9MT09HX19fUhISPBqcLvdqKysxPb2tqDWjo4OFBcXs3N7e3uoqKiAy+USvJeZmYnBwUGo1eqAZxVSgXs8HpjNZiwsLDBler0ew8PDSElJuaBcbvD4+Hj09PQgKyvrSgdJAn56eor+\/n72IYmLi2Me51MuFzg52mAwoLS0FElJSYJZETQ4Vcr8\/Dyam5tBDiDorq4u5OfnQ6FQ+BngC56amorx8XFoNBpBQ31TvbCwEJ2dnYiJiRG8F+hAUOCXoZVKJdrb21FUVMQLTUZcC\/Dl5WVUV1fj+PiYObampoZ9yAGB5L8HPzk5QWNjI2w2m+h0oy5NJSC2q9ODuc4eMal+C37TIi46vyP0YFBdPUKZRJl1Cy7KTdfo0G3EQxnM9zvvsP9rH4l3E2F8UhVK1V5dIYs4B\/t8Zx+OnQ9eA55q05Co0sGlfIDRe+Xe79\/8mILu9NsFpyi1D6F+aZbEUSEBtztteOuwINv5Ha83vwY0nMBH75fj2c\/PsLitvOfULyySwIcEvN1hwSenjUETfCCxqQxo0ZhgdltR+BeeT+JyX0FbPRF01EMCLjbiFo0JH1WGKyNO0AQfrIQEnIykGv9yuAWq8UeHHj+7t+6k+tV42u+L46mYx7mSpDkpDxl4sBGS+r5ibW1NsmGjFMbR2EjM6ChYXQq9Xh9R4BkZGWx0JTd8REV8Y2MDvb29mJmZAY2I5ZSIqvH19XU2Jb0FlzHkNzfiXHOrqqqCyWSS0cfCj\/ZNdZrRDwwMYGhoyG\/uTmPtlZUVtsBwOByg7YnRaERZWRlUKpWwIu49zo18qaGEE54Dr6+vx+TkJOvsfAsHbqxNb4CSkhLs7u5iamoKOTk5aGlpQWxsrCC8N9VJaUNDAyYmJpCcnCx4UY4DHHhUVBTOzs7At2k5Ojpis3yKMo2eOcjFxUW2sKTvCgoKBM3zgnNRJw9yG0rB2xIf4MCzs7NZejudTr+I0xlK6ZGREeTl5XktoKVlXV0du9fa2oro6OgrrfMDD2e6c+DT09NYWloC\/X051WdnZ1ntX85MqnuKNtW8mH2cF5xbEOh0urDVuW9zo9TlA7darVhdXcXY2Bi0Wu2FqNL\/7HY76w+0Pb1KBMG51U13d7fsv6bEgvM5hCDn5uZYpxfTpwRTnbzIidwdP6zgvs2NGh69HqhbtrW1oampSdaOHyz4P6U63+uMvqNao0hTGpHI2fHFgEvV3P4AVH8wv+fKEuIAAAAASUVORK5CYII=","height":112,"width":186}}
%---
%[output:88e5f8f9]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAwJJREFUaEPtmj9oGnEUx78HGeogVANSgpQe1EAnp2oQV3EyZAho3IJDBtFJUMmQSaJEEA0SMki2BCGQIVN3wT+dMnVIodAhlAxSSNAOwpX3oz\/R68ndKZ5n4g8EOX+\/+73P+7737ng\/BUmSJMwwHh8fkUwm0el02F08Hg8qlQocDsfwrt1uF7FYDHd3d6o7HR8fIxwOs3n39\/fY39\/Hw8OD6rqtrS1Uq1XYbDbVuTRBmAX8+fkZR0dHuLm5YZuJooizszNsbm6ObT5v8PX1dZRKJfj9fk3QM4EPBgOcnp6yDw2r1co8rrT5vMDJ0cFgENFoFE6nUzP01OCUHdfX1zg8PAQ5gKBPTk4QCAQgCMJ\/BoyCu91u1Go12O12VUNHQz0UCiGfz8Nisaiu0zJBd6jLodfW1pDL5bC7u6sITUa8CPBGo4F4PI6npyfm2EQiwT7kgElj6cH7\/T4ymQxub2+1RBObQ1WaUkBrVedrqLKbJtRX4K9Ncc3xvQQTdVf1JWDSZOIKXJObXtCkleKLELPw5Qd+dv\/gvf0N0kHRUBMWpvjV11+IX30bwqaDHwyFXxg4QRM8H3uf36G698kw1Vfghrn630byUCe1SXWjxsIUJ0Aqbo3vv+H\/+NbQ\/J66EWGUKvPcR2g2mzM1G\/UYR+0hvS0iPffXM1cQRdEwcK\/Xy1pUZoA3TPF2u41yuYzLy0tQK3jRw7Di1mq1WDd0Bb5gyV+v4vLitrGxgYuLC7hcLqaJ\/Bjn4OAA6XRat16mDXUOSI17DsavFYtFVpB4m5i+64U3JTjvnpKM\/LRC6Rr9TgCpVGosKrTIb0pwJaO4upFIZHh6SYCTrqvBmw681+tJdEgwqvZobvMw52DThrvpwOmVVen5Ks9vDs5TgIqgnjw3HXg+n5fIKPkJph7wQqGA8\/PzYbQrvaSYDnxnZ0dSqtKTwOWhTtD0jwVeFCetMx04PceVFNJS3La3t9khos\/nGyuA5Awao6lgOnBSXOmgflIuyx9n9Xod2WwWai82ZgP\/C0X8qbBlIG\/LAAAAAElFTkSuQmCC","height":112,"width":186}}
%---
%[output:8ff44670]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAjVJREFUaEPtmL9rIlEQx78b5NCAEBUkBItsI6SyOdTCVqy8ShDsxEYQrQXhhANRsBAV8RpbK0E4\/wXBH1xjdYVFOgkWElBiCBKPeVxCLufd7kb2rebewHazb+Yz35kpRtput1vsYfP5HJlMBuPxmL3i9XpRq9XgdDqfX10sFkgkEphMJoqRisUiotEo85tOp4jH45jNZor\/+f1+NBoN2Gw2RV9ykPYBX61WyOfz6Ha7LJgsy2g2m3C73b8F1xvc4XCgUqkgEAiogt4LfLPZoF6vs4\/MarWyiu8Krhc4FToUCiEWi8HlcqmGfjM4TUen00EulwMVgKDL5TKCwSAkSfojgZfgHo8HrVYLdrtdMdGXrR4Oh1EqlWCxWBT\/U+OgudVfQ5tMJhQKBUQikZ3QlMS7AO\/3+0ilUlgul6yw6XSafVSAv9nRg6\/Xa2SzWfR6PTXdxHxoS9MIqN3qT\/\/QZj+YVhfg\/5viqvv7CBw1b\/UjYFKVogBXVaZ35CQUN0LMr9f3mN0\/4sJ8gqRs5pqCYYp\/u3nA5x93z7DJSzNXeMPACZrgn+zT+Qd8uTrlproA51bqX4FetzqpTarzMsMUJ0Babt9vN\/h4ZuI6328+RPBSRc840mAw2OvYqCU5Og9pPRFpeV+LryTLMjdwn8\/HTlSHAM9N8dFohGq1ina7DToFG23clttwOGTXUAFusORCcb0FEK0ulpvePfbv98WM611\/MeNixvXuMTHjOysglpvejXdoy+0nuH\/7oTpxKZAAAAAASUVORK5CYII=","height":112,"width":186}}
%---
%[output:41734b31]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAlpJREFUaEPtmL9rWlEUx78vSIkBoSpIAg59HYSQwaWog6s42S6C4GYcGhCdBaE2BVFwEBWxHezoJAgV+hcI\/qCLgdBBaDKZIFQKSixFYrkXImlq+96rvPvU3gNvO++e8znfc85whPl8PscKNhwOEYvF0O126SsOhwOFQgEWi2Xx6mg0QjgcRq\/Xk4yUTqcRCASoX7\/fRygUwmAwkPzP5XKhVCrBaDRK+hIHYRXwyWSCZDKJer1Og4miiHK5DJvN9ktwtcHNZjNyuRzcbrcs6JXAZ7MZisUi\/YgZDAZa8WXB1QInhfZ6vQgGg7BarbKh\/xmcTEetVkMikQApAIHOZrPweDwQBOG3BO6D2+12VCoVmEwmyUTvt7rP50Mmk4Fer5f8T46D4lZ\/CK3T6ZBKpeD3+5dCkyS2ArzZbCISiWA8HtPCRqNR+pEC\/Mk2Hnw6nSIej6PRaMjpJupDtjQZAblb\/e4fstnXptU5+P+muOz+3gBHxVt9A5hkpcjBZZVpi5y44lqI+f78Ha5urnCwd4Djo5dMU9BM8Y+XDbw+\/4LbnX3s3F7j5MkuU3jNwE\/PWqh\/PVyo\/MIywunRU2aqawb+6vMNPlz\/WIA+33+EN4d72w9OoAn8nRFoAs\/KNFOcAL69+I5P32Z49liHE3GXFTONoyk4U9IHwYRWq7XSsVFJ8uQ8pPREpOR9Jb6CKIrMwJ1OJz1RrQM8M8U7nQ7y+Tyq1SrIKVhrYzbj7XabXkM5uMaSc8XVFoC3Ol9uavfY39\/nM652\/fmM8xlXu8f4jC+tAF9uajfeui23n0cI\/qF8SG94AAAAAElFTkSuQmCC","height":112,"width":186}}
%---
%[output:24b3466e]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAABG5JREFUaEPtmktIVFEYx\/9XRmMaXaiNCzNhGDR31sYREReCCII7QTFQ1IULH4UYKi5kBFFRMF+ooKggpiG4ENwLvkYX4UYIN0bmwsIptCTSJr4TZ7j3zn01j9tUHhgQ7znn+37f68z9zgg+n8+HMI6zszM0Nzdjb2+P7ZqTk4ORkRGkpKT4pZyfn6Ourg4HBwe6knt7e1FeXs7mHR0doaamBqenp7rrcnNzMT4+jsTERMW5QjjBLy8v0dXVhdXVVSbM4XBgYmICmZmZEuGRBk9OTsbQ0BDy8\/NVDRQ28Ovra4yOjrIPjYSEBGZxJeGRAidDFxcXo7KyEmlpaZpRERZwypaVlRV0dnaCDEDQAwMDKCoqgiAIAQqIwbOzszEzM4OkpCTd8BWHemlpKfr6+mC1WnXXKU0IGVwObbFY0NPTg7KyMkVoUuKfAN\/c3ERDQwMuLi6YYZuamtiHDKA2\/nrwq6srtLe3Y21tzXC4UZWmFDBa1WljXtmjJtRvwf83jxuO7yicGHJVj0ImQyrdghsy0z806dbjZjjT+8oNS+onxNgsiLl7n4n88fU9+9v68JkZKvhlmObxqzcv8Hm9B3HOeEXAWGcDYp2N\/me+t5PMKPIRLiOZAv7t3Qq+vH6u6dF33x7hSHiCm5sbPLhzgKyYl6rzrQ+fhhwhpoATNMFrjbU9wL34602uq9KH0hz12XcelMH2eCCk1DAF3IjHvfZn+CC4GIzd50HihxeqYARN8KEMU8BJQcrx7x89yvl9zxUQumrzYxXmBmMA08CDUS6Sa4SdnZ2wNhvDoSy1jfRaR6HKERwOR9SBu1wu1rqKJHzUedzj8WB4eBiLi4ugFnGkRtTl+O7uLuuS3oJHyOX\/r8fFxe13etxyRywvL6OjoyPAP+IrICPO46GelZWFhYWFgH47tbO3trbYxcX+\/j7o1qS2thZVVVWw2WxGRLA5Eo\/39\/eDBBtt8Iul0Fq60wqlyU\/7cXCn0wkypvyigbezqfJXVFTg8PAQ8\/PzKCgogNvtRny88kuQ3CIScN6+pb44v6gzYkLebc3Ly\/utdUp7a4F7vV7WwycvUyRxyI2NDXZRSf8rKSkxorLU4xx8cHBQcpTIwzg1NRWzs7PIyMhgQvgFQVtbW8hHkBY4PaOQnpycRGFhoR+QLitbWlpYdHR3dyMuLk4XPiDUaQUB8EHQS0tLkvCXpwQp1NraCrvdLrn6DeZI0gInPcbGxiRGJz0p78nblPNG0zTgm1t9fb0fnHuSckkc+vLI4BEhBuUAwRY3pRwng29vb2N6epoZWV5j1tfXMTc3x66n9YbE4xxATVkSPDU15d9Tz6NqxVKrEGp5XKv4ku5U6cUpqAUvAeceTk9P91dncX7z3KYN6ZcJ8lqgdMTJlaFooXCl0djY6K8TfO0fAefVmZSgY+nk5IQByqu8WhE0Ak6G5OP4+FhST\/SOMy2P07OgQ517nF4OqMCpfW+W57TRkCbD0t15dXU1O5Lo3KWfjojParOK209Ns3G\/CMutDQAAAABJRU5ErkJggg==","height":112,"width":186}}
%---
%[output:1b67e957]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAD4AAAAlCAYAAAAa0FocAAAAAXNSR0IArs4c6QAAAkJJREFUaEPtmL9rIlEQx78LNgYsVCIELLKNxV0hIUQtbEUusJ0g2BkhKURriYU2noKFqIhcYUorwUJI\/gHBH+E4LFLZpDJgwEaJjWB4D\/LjPO92N\/J2NfcebDdv3nzmOzMsIyyXyyU2OOPxGPF4HP1+n3pxuVwolUqw2WyvXieTCSKRCAaDgexL2WwWwWCQ2g2HQ4TDYYxGI9l7Ho8HlUoFZrNZ1pYYCJuAz2YzpFIpNJtN+pgoiqhWq3A4HL89zhrcarWiUCjA6\/Uqgt4IfLFYoFwu048ck8lEM77ucVbgJNF+vx+hUAh2u10x9IfBSXc0Gg0kk0mQBBDofD4Pn88HQRD+COA9uNPpRK1Wg8VikQ30falLkoRcLgej0Sh7T4mB6lJfhTYYDMhkMggEAmuhSRCfArzdbiMajWI6ndLExmIx+pEE\/O3sPPh8PkcikUCr1VJSTdSGTGnSAkqn+ssdMtm3ptQ5+P+muOL63gFD1VN9B5gUhcjBFaXpExlxxfUQ8+ruBx6eHnCwd4CzrxeahqCb4tf3LXy\/Tb\/Cnn051xReN\/DMbRo3929\/gN8OJSRP3hLBWn4OzjrDq\/5XS\/3yJI3TQ0mzMHRTnBCS4fbr8SeO9o817e8PLyI0k4XhQ0Kn09lo2agmNrIeUrsiUuNfja0giqJm4G63m66otgFeM8V7vR6KxSLq9TrIKljvo9lw63a7dBvKwXWWnCvOWgBe6ny4sa6xf\/vnPc46\/7zHeY+zrjHe42szwIcb68LbtuH2DHxj+6EVkSmrAAAAAElFTkSuQmCC","height":112,"width":186}}
%---
%[output:70b186d2]
%   data: {"dataType":"text","outputData":{"text":"\n=== Resultats du SNHT ===\nVariable analysee     : BsG_S11\nTaille de la serie    : 259\nStatistique T_max     : 5.2980\np-valeur (bootstrap)  : 0.5630\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n","truncated":false}}
%---
%[output:68b42fb9]
%   data: {"dataType":"warning","outputData":{"text":"Warning: Ignoring extra legend entries."}}
%---
%[output:3ada3286]
%   data: {"dataType":"text","outputData":{"text":"\n=== Resultats du SNHT ===\nVariable analysee     : BsG_S12\nTaille de la serie    : 259\nStatistique T_max     : 6.0402\np-valeur (bootstrap)  : 0.4600\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BsG_S13\nTaille de la serie    : 259\nStatistique T_max     : 5.4473\np-valeur (bootstrap)  : 0.5350\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n","truncated":false}}
%---
%[output:89e2f9bf]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAALoAAABwCAYAAACpfWojAAAAAXNSR0IArs4c6QAAHFFJREFUeF7tXQl0VkWWviE\/DSiIsi8JBEE4LLZRUDKMSnBB4SADguOCcxAVFBuxWVwAERFRXOhxO+PewOgRnQPao4i7gHoktCxBHLUV2gSDgQ7EBYGACZn+Krk\/96\/U+997\/3v\/kvyvPBzzv1fLrVvfu3Wr6ta9GdXV1dUUpIADDZwDGQHQG\/gIB91THAiAHgAhLTgQAD0thjnoZAD0AANpwYEA6GkxzEEnA6AHGEgLDgRAT4thDjqZNkA\/dOgQ3XHHHfTGG2\/UGfWXXnqJWrduTRMmTKAffvgh4v1pp51Gzz\/\/PL333ns0a9Ys47tWrVoFSEpxDqQN0PVx+PbbbxWw27Ztq4C8b98+9fvmm2+myy+\/vM6wvfLKK\/T444\/TkiVL6JRTTiEuf8kll9Dtt9+e4sMckJeWQC8vL6frrruOysrK6gDXKdABnQceeIAKCgrUhxJI9dT+mNIS6ADo008\/Tffff39YerOEDoCe2oCNlbq0AzpUEOjaN9xwQ4TKwUDXdXTOF6gusUIsNcqlFdB1vVyqG04kur4YhX6+aNEiatasWWqMZkCFJQfSBugmvVxyxQnQ5WI0wFT94kDaAB2LxquuuoqwlZiXl1dnlAKg1y\/guqU27YBuYhAWpWeccYZxH71Tp05qZ2bz5s0R24tuGR3kTy4H0gboyWVzcls\/evAXKl04nFpeMo2a541JLjFJaj0AepIYn6hmq8p30a45g6hy705qN2NFAPREMT5oJ3EcgCT\/x1OT6KSR02nP4suo1fg\/BUBPHPuT39IQGkJFVEQ5lENraE3yCYozBSzVK4bPpfK2\/eLcmr\/VZ2VlEf55TZ5Vl\/e\/2kf\/\/uznio77\/q0H3Tg4W\/29s7yCln9WSgO7taQB2c3p119\/peObH0+hUMhI8\/DGFyjwda7qQo0zG4X\/fu\/oh3XyV1VW2dYXjTF9Gveorb8rfX3kG0916e14oU3yAP22qysif9lSqvjov6nFkPEUapsTJuvXgpVUtngslR4J0Z\/K+9DmXfu9Yiah5QcOHEgPPfSQZ7B7Avqe\/Ydp\/JIv6KGxvVTnb13xN1o2oR+1b9GEPtn+E438ry107aBONG5AGyor20tt2rShJk2aGBl1Uft+tCuzmDr8lk2ZjRqF\/36\/7Ms6+Y8cOUzXthlOZc32qPzLyt+Kyvzr2g6nkkY7w3nHtxqm6kdavWtLBG2cF++4br281W8moqqqkjIzQ0ba9LKScMkD9Bt5i6v\/bqwL7zY0\/jhcvHNVV8ooL6YebfPDsxQk+Q8LLqY24+6ndxfdQNM2N1Gg6dy5c0LBGmtjGzZsoEcffdRyS9hNvZ6ADmk+53+30+t\/yKXmTTLp2mX\/RxPPzqILercmqAcflX9Npx\/Xg54p\/Qtd0xrALCUMCBIDjYnd3fh7I90AmynJ\/FZ5THWb8lZVHaUu1E1l39T0k4jmkF9vK9pvnVa9vWh029XLdYGHyKvzEG1DHfuOvlNkQJqXL5tOHW59ld6+YzT9cWPICBrMpGtprSpTTMU0j+a5wVDc8tqdfbhp2DPQn\/2khP48vq9qE0Af0rOVUl+6UTelHijm7+xOJY2KqTKr0g1tQV4LDoRKQgrQ27O218mhA\/3nN\/6T2t30HL01bagR6PNpPt39z\/\/0hGfJBny9ADokOksJDAz+VeRVWIIX7+P1IaBuJFm\/bE9v283vcN2VNQumUKikTluy01a0SPo4D5fT6cbz7HOzqfSlUtUn+d4E9I5zVtOGzzbSuAnXR0j0pbSUJtAE1cw1dI36eDBmPG5LaIl6jmQyetMN42Q\/YXJRWFhI5513Hm3dupWOO+44ZfNfXFysLEY\/\/PBDys3NVUU4nw6OlAK6leoConl3A38vL1hOs\/JmhaW8CfFgNM8CfotzU\/uyPb1tN79V3bPyqKhmAqPlywui9tVEi\/4MvznpfJPvkEd\/r6sunRd+Sn\/d9rcIoIPPmHWRdOkNoGPskKqpxpEbgP7OO+\/QlClT1G\/c2Fq4cCGNHz9eXUQxgZRB\/cQTT9BFF10Uzoeyjz32GE2cOJG++eabMPhTFujRFqN+AzWozz0HeDHabvJz9NfPv6Txty0IS3QGcz4dW7zKFnhGZqkeDeiQ1LAjQoKUB4BxsQWSfO7cubRgwQLClcTJkyfTjz\/+qPLBEnTo0KFUWlpK27ZtM64dUkaig2C5vfg\/E3+vFqJBSh0OYEH6j8Vjaev+pjTjm45hQLFubqWL6+9NqgtshC688EKaP38+zZs3T92ygt0+UteuXcOSmiU6qy4jR46sXxIdHeKLDPibLxKjw\/w14rm8yeP2uRfIuKWNp2Rcor7yyivDVo5WNCeKNv1it9SNndKmS0fWz6GDQ2rriSU6DtQg9XWJzvmtdPfBgwc3HKCjk\/fddx8tXrxYfc24ooYbOrfddhvdeeedNHv2bMUPzoO\/Z8yY4fi5l3uYbmlDW2yzjimXzXnxzERzImmDB4KioiJ1I4ppvOKKK5Q0dUqbSQ3IoAw1PgxmBi9\/BHJhawV00CMlOteB9nQdvV5LdCkJ0Lnly5fTpZdeSo888oi6NIzbNywhkRcfg9PnJrvxWKWoHW2YjbBAGjt2LM2cOVOBCu2jnInmRNKmtwV6cnJylHrglDYT0OXWIkAN6Y5FKoCOJNUaK6Ajn5xVeAYHbdDbMZvjI4WbkWnTplFlZSVBdQEmdu7cqfT2G2+8MWLWlx9LtDsEbrDgaR9db0gOAACPa2ZI6NSgQYPUwLh5bnI74aZzMq8dbdwWS0wJdBPNyaAN\/ZEzDCSkU9qsFnZyi5H5xaAP9tENaIM+zNMrS89UAboT2pIFdDe0sa7O6wcrPps+wmg7GHwyilPRrtRV6eQAe7JTSu26sDqCqZQZbDXdJ0N1YUluRxurByaJ7lQ9cAsMN7RJSc771m7UKj9B47afseb3k2bPqgsGCytsqUdaLeASuRjlj8opbby41IEej8WoW9qQ37Tgc0ObCTTSxsUExmRL9pQBur4IAbPYBQR2LvgQQV5IlmWcPPcqDWR5O9pYB8ZhB+vo+mLL6nK1Gzrd8o0dLsk2eMvWip86PSbQmPRzWU6aAPDHCcdPSHyXFrML6ENi13y8E4PdtxdffFEdILEgwaJ22bJl1KtXL7X3LpOsU\/LdD557luhuBjjImzwORAM6thelTg5Jj310CXSUX7duXRjMDNg5c+aoXbQPPvggLBycAB3lsCOHvM8++yxNnTq1jn+clJHoyRu2oGW3HIgGdNjG6ECHHYxu1AVJzACV7ePkc8CAAWoHiKU0VK1oEj0AutsRDPI74oBXoKMReQoq1Qx5xA+pD1WFgf7ggw\/WcdUtPZwFEt3R8AWZnHLAD6DLtuSJKHRotk6Evn7qqacqS8e0kujSTkNfbDgdJK\/5\/NT1vNKSrPLMg6VLl9LKlSsVGf0W9aNJzSYpEwB93xyqyzOHnqHyx8qVhIYZAhJv00pTWwl03rVCXkh6q8Uoqy4wGYGpLxanuOYn\/Vj6OW5xX4ymgsN8PxmWLKB6bTca0K3qHvfAODpQcCDs\/13f\/eHdEN3enPf3UwroBw8erMYRPRJOMvGlYnsN++LYLtIt56QlopV1IDNOGknhGXQz2MEgsgQs8LBVxZZ4komsw6EM09aiRQtlaIVZAcZiMBSDNLC65SJp47akoRbbS6MNuX1looN3B5yUkRacev8l76zesWCA0RZ2MrBNG+0mD48P7EasAhKgLUjiHTt2KAvTE088kU444QSavGgyFTQroM2vbKZVs1apYet7SV8auWgkbXt9W\/gZeP7kk0\/Sc889R7\/88ovKBzrZVR97GY42blZ8wTkHEujRPRP7KaAy7IAuozrgNggb2XDMHzjOhxWd\/DikhNAlOhMvB0+2gbJcF7acAPRNmzYppiLJcCwcV0jfZ9XbZPAiHxguP+zXX3897FORLxDImEboHxshsTDQy7C9SUlJiaKPw73IfoFW9sYL3kl+yQFlvvbv318NvGzLdJPHCdBBx4oVK2jv3r1KPYDBHdfP5x3oc8+ePSPokvSzcR6PBWiRdMuyVuPGQRZQL4y85JgyPXFTXaIBnW+KsHSXJqLSKaeUVPo0aAV0XbpyGyjPTvdZiljNNlZfvO603wQkZjrT9\/DDDyvSTYdcuqddWYZPhOVMoM9SUpqhDZ1uBiveXX\/99cqijz8Wqz7qMwLzXV8Hcb4uXboocEkdHR8SLDbRBs8GbGqtv2Og81jgtx7ahsvedddddM899yjrRNQrhZeOKdn3pEl0VjOsokDoOpsJ8HZAN7lrjifQJZjlRwnaWXLLyHX4IKOVwTuOoKEPon4pQUa4k77WTUDnD9Fu+raT6DrQb7rpJtqyZYvqExaB2Btfv359hHzq3r272jFZtWoVffnll+pv+OPhU1F8yEj4bSp7yy23qD11JOQ9fPgwYZuxT58+NGLEiPDfME47cuRIRL2\/+93vwrTs2rWLbr31Vn\/8uriR6Lq05t88GKZdFTug80D4LdEBPp41okl0qz6xjg9w4hIJBk+Pb6RLI319w3XLdQ4GHnqptLNOBNDhPAr69WeffUbV1TUXnjMyMsJ\/82\/JD86n50U5JP29qazehsyj18O\/ZR5fPXWZ9HA5\/fLUJnV0lnIMJqsIbXZARz12OjpPlzqQrKRdrDq69IEOf3+sy\/NUzHRIvfnVV18NT\/28ZgDvWE\/lMqy\/m9Y00T5EO4lu9aHK56wTQzXYvXu34jd0atC5fft2uvfee9XHnJ2dHSFtIZWtJDokL96Zyo4ZMyZCSkuJDimOej\/99NOwOYGkR0p09MFX34tyioVuCN3K7a4LiDIZ3zgBOoNdTo1yx8ct0JFfGjvFuusiZyhdJ+a+6qeFiFsKfVjuYGHBh6SfCJp2cXRVzg+gyxnFtMshd6gkjZKHWDjio+ax4EWjqSzyON3Ji7br4uQjdpon7vvoTgkJ8gUciCcHAqDHk7sJqjuIaGHP6ADo9jxK6RxBRAtnw+MZ6Fb+0dE8fKRXHq2mji2PbRk5I8v\/XM2GXkDwGVeZ3YV++6Cuz3X\/W\/S\/xsaNGlEos2bHA0mPaFEfHf074ZIfC1JPQI\/mkg4g\/8Pyr6hPx+Pp2n\/pQAcPHlSOJk2BADqNupgaf7+TfsvuQj\/85W3LvsNVQrR6ojGta\/8+FPq+mCqzu9KODZ\/HXA+34YUWSafjevYVU7NNy6nd0GsjHP2jLkj1TdMH0cNlPWnjVzucYKde5fFji9ET0KP5R+dAAA+P6UnDep9Ae\/bsofbt21OTJk3rMLlVv5610rYrUU5XoqJiBfpD734Qkffw4Yqo9UQbvROGQaLXOP8vK9wWrqftqBHh52jzwo8yqIiKKetoF1p9JLJ9rp\/rqqyqpFBmyEiriZaRTUPKkfbaIfmUU9vHxpkZVLljB1XnnFynv5JmVd++YgqdlU+05lg4Go5oUVjrcq4+Ofp38rX5FQzAM9Ct\/KPTkCG0c\/PX1KllTYQLBoWpc5C0pgTpq6do9ThhXFgi14JUb7tIeHnIqg1aoNdrotdEq16upFbtyGG3u1oGruNQ52zaufIt6pXXT81CESknh+i7Gkf\/pogWftyvdMPHeOf1Y3sVNMYP6N26KSkdJPccKAmF6OPX3qXLbpoQFehOI1q4pyB1SqQM0C39ow8ZQiWfRIZJYfZlVdZEvsCA2iU3ee3qiud7nU75m\/922mfkOzc7m14qLSVZNhydrVaiA+h2ES3c9tnkNNRultAP03QjNhMNJv\/q8sI1H0ilBNDt\/KPj2Bv\/9JQ3a1ZY2hfUGv9YDYibvG4H1c\/8Op3yN0HdELObXZ+t6NJ3HxjoVhEtYumf7mPRBD5Zr5VjJTZdlma3XI4\/jLKyMmWqK01+5cks8qcE0EFI4B89Fjj5U4ZVF1NEi1hbMAEdz4YPHx5hViEtMdGWG1+UCOuCq3Mww4YFJT7gNWvWKMDrngZSBuixMjQo550D0SJamGpHsBasmrDetgojbFJd2MBPvzKHNqSnNqnC4EN46qmn6M0336TMzEyCye35559P2CpEqleqi\/ehCmrwygGriBamehGxiIFes29TN+kSXQISuXGDCvcTokl0vjh92WWX0erVq9WtpUaNGqly3bBJUd+A7jaihLSGcxIFwy0I3NLDDI9XhAs39HiNauFkimeJjn67AToH1pLBDziEiwxGwFf98LFw8AdEDIcnAMQqmjRpknKFUa+ALjuTCtEu3NIT7wgXbunxGtXCCdCdCI5ouy7yRlm0S+D8DreHAPDTTz9dXfp4+eWXlU6O20r1VnUBo1Mp2oUdPYmOcGFHj9eoFn4B3cnH4DQPzBuwqwLdHZcvzjzzTBo2bJjT4iqfX\/3ydGAkKbaLKJHoaBd29CTa8b9TesDTWKJa+AUIVyhMQGa\/+uUL0J1EbUgk0J3Qk0igu6En1qgWfgEiAdh11YRf\/fIMdKdRG9A75I13oC6n9CQqwoUberxEtfALEK5QmIDMfvXLE9DlHir3OZnRLtzQk4gIF27oAf+8RLXwCxAJwK6rJvzqV8xAl1uFTLldRAlZxu9oF7HQw\/pwPCJcuKVH95ED2txEtfALEK5QmIDMfvUrZqAnoI9BEy444BcgkmXUJU9VpfcFv\/oVAN0FmFI5q1+ASJZRl1TzpCGZ9A3pJYhxAPRURq8L2uIJ9HgbdenOU2UUjADoLkCQDlmdAB0BuBCIC07\/4fzflJJp1KWfIegee+Mq0Z04Eo0XkEwOSK3awkAXFxcrc1Er93jxojMV6nUCdESxYKAjQJcV0BGWZcqUKep1oo262EaGd8Wc9MsJ\/y1VF5OXVt29nJMGvORxCnSn+bzQkuplnQCCJTr64gboiTDqYhOJeLmOtgS6HeOieZJl98l9+\/al\/fv3K7\/csC3Bc5YU+tYZbzdK3+YYEJiF6r7M2Y016uAgBOzfkF0ag34cTiGGJf8NKSHrZ0ei7Cbays+7Pp2bvPRiWpV1s8NSbF0uWLBAfSdz586lwsLCMD+sIlTE8lHZjZfTOpNh1KWPA2jVt6rtrvPZ9c8S6HbTvxOgo3EMJnvhZeIhITjigYwyoYNFAp19l8MbK\/KZoibIiAoMbrQ9c+ZMZVwkPeTqju6lp2CpC+r9lI7z9TI60OG6Wve7LqNpsLN\/u0Fy8t4voDtpy2meemHU5QfQ2SOvrlpIQDgFOtum6N5rZXgQE9AxKJCqiAnEUTpMrptlNA95LUzaidvdZzRJdL4TaeUam8OKOwVPtDWK9Lnutb5UKe\/XBxxXie4n0FlF4Qu10pe5ruJYhRzJzc1VM4z8OKyieciB1k85rabVAOj+fx5xB7pdA05UFz+BDutHKbGi6fI60NEXqC8m3+Uy0obdMMnTO6gk0WiSHyK2yQKJbsdd83s7HDqt1dOui1WkDKtYPqxaWIGU9XA9Ch3KmdQOlu52El0HKKsmJvr1RY8eekYyXkbm02kPgO4UgtHzxR3o3Ly+jy7DJlpFynADdJZ2iHYBG4f8\/Hxau3ZthHohdW+OinHOOefQxx9\/rKJscEhFLHChVrRr1442btwYEXdTLl75JC5aDFXJfn0nQg8daaI9AHo9A7o\/5Aa1xJsDfkm+VDDqkvdR\/epXYOsSbwQmqH6\/AJEsoy6os1jz8BYz2AYV069+BUBPEBDj3YxfgEiGpy7dqItdaaQU0OXWm36yCL+LODTo0KFDvMc54fUjoIEpqIGJECsflH4SzcFnEQ+VvWHVqX\/+\/GM+IGtDzut5UA8O03C+wQnrHhzUvfbaa3TWWWdR586dw+\/g+QGqBoLl4hQcgXN37NhBCMo7ffp0JZHhvAjh2bGh0Lt3b1UWrjBeeOEFuvjii8P1cXm8RxDfFi1aKA9fCKor+xVLBAxPEt3q2hyO2jG4IBCemUaPHk1wNmkCxu6mu6lDxbEPoaqqSkWjsMovB8aUd0vLLdTxcEeVTdaL32hrRfMVtHt3U7o3dH1UnNnRgQC1+GeXmA9waB8kfzgQSwQMT0DH12q68Aw9iyV93u15dEb\/M+jco+cqxzUyrdr\/BVFOEY3YNyL8GP4\/1nxXTSedvpUGHqrx02eVkBeSB9t8XHfuabkR2QH2DofzKKsyizYev4Kq\/vwfVFZ2PBWOGuW6blkA0TuczFTMh4YWicIfyLqvJdYIGJ6Bzu6BQTJcuw0aNChiEfHd34+Zg+b+nEtj94+lklAJFTQroMKWhYRni3YvCktfgHfgWTUAVxIZIShyimjUT6Moa\/vZVNLjE1V2d5Pd9PvykfTHraMigM4SfWPZXippXEIFTQtU+cIff6KJjS+k0Z+PjsiPdla1\/oJWtNhI95ZcQKFQD+Wh8KSfT1If0fpe6+lfvx1HHTpURIyKW6B7NUpyD4mGWSLWtUjcgd79uu7U6pdWVH5qOVVmVdL2s7erMN05Rfk05tcx1KGiIqxqYGig069fv54ODGhDRTnr1EeBgAEVeV+rkQuVhCinNv7K3cV3q7wnn3xyhN5oNcRct57\/qfZv09r8pURF+eqjgPN95M3YmUGlPUuPVZdRTS+\/\/Ir6DcvMfv362aIp1oGxrThNM8TKT89At1Jd\/NZN8ZEw0OM1xhUDK2j\/gP7UYuMmOpR3SDXTrKA3VWZtp9+yOlPjhRdQ8+Yr1XMsjvDPLsU6MHb1pvp7eR1OBgOQ24ix9CFWfnoCerTFKDqRiN2GWJjlRxmnK\/9YB8YPGlOxjnoJdDBSbi8GemhdaDUEoKMPiE7BJhe4sghbeyTeUpamIjCRgBkILr1MnTqV+IIzm3iMGDFCXXvkAyLeu4c5NdZ5MOWQLi8kV2PlpyeJnooSI9VoshoYhDRyGrQvP79ur9audd7TWMoj7BL+sTBbt24dwXZej2kEgMMt9JYtWxSoWU1h1eXqq69We+vz5s1T79gXvQnosC5FwkERyps8lyUF6G4c3evS389AAG7pAC26M088k1LJSqI4h9cxkJguRODs5u67ndVWXV03X8axSOm2lcRSHrTNm3esD3zxXLfNZ6mO\/7OUlxIdsY8wPnPmzFFAZ9XFBPQDBw4QG+2hPtMYJBzobh3dg\/AZM2bQ7NmzFff4trfVcxldIdpIuqXDKgCACfi2CHKQoaFIdAa6XZQ69hqAQ8L333+fpETngBGDBw9WqgtLb\/AIM0ZO7RQSLfBXwoGujzEISIVAAHZ0WAUAMHmydYBj2yyxDoxtxQnMgD4w0NGsnEHxG0G5oMPLC+omHR15YV49efJkdZYh4yEhkJfU0ZHXFK80Vn76pqPbObpPlH90Ozqi+UWHisFJ2px7wVSsA+OlzYZcNlZ++gJ0J47uEwF0J3RYAV2Cg9UYPuX1ApxYB8ZLmw25bKz89Ax0p47uwfx4BgJwSodVAAAdHKgPyest\/VgHpiGD1UvfYuWnJ6C7dXQfj8Uof0BY4Eh\/LHaHWXwXFEBmIzTeQtPfJWNgvLTZkMsmHOimbaZkBAKIhQ4AwQRm\/dDDqzRHO7EOTH0Ha4MyAajvg5EI+tMV6Fa8rbcmAIkAS31uoyEAPTABqM8ITBDtlgdGyurdWTJYAJALCwCKpTxO\/2stAJT6ldYmAM6GKb1zWQH9nxYA5NACgAwWAOTCAiCm8qCt1gJAAT1tTQDSG77Oe99QJHpgAuB8zNMyZ0PR0QMTgLSEr\/NONwSgO+9t\/HPGyk9PB0bx71b9byHWgan\/PY9PD2Ll5\/8DibQyoGI1Hm8AAAAASUVORK5CYII=","height":112,"width":186}}
%---
%[output:8f8506a0]
%   data: {"dataType":"text","outputData":{"text":"\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 203\nStatistique T_max     : 19.2920\np-valeur (bootstrap)  : 0.0010\nPoint de rupture      : 2015-11-01 00:00:00  (indice 152)\nDecision (alpha=0.05)  : RUPTURE SIGNIFICATIVE detectee\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 151\nStatistique T_max     : 34.1473\np-valeur (bootstrap)  : 0.0000\nPoint de rupture      : 2007-10-01 00:00:00  (indice 74)\nDecision (alpha=0.05)  : RUPTURE SIGNIFICATIVE detectee\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 51\nStatistique T_max     : 14.1758\np-valeur (bootstrap)  : 0.0110\nPoint de rupture      : 2016-03-01 00:00:00  (indice 3)\nDecision (alpha=0.05)  : RUPTURE SIGNIFICATIVE detectee\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 73\nStatistique T_max     : 7.1639\np-valeur (bootstrap)  : 0.2180\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 77\nStatistique T_max     : 6.1963\np-valeur (bootstrap)  : 0.3260\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 48\nStatistique T_max     : 14.4170\np-valeur (bootstrap)  : 0.0060\nPoint de rupture      : 2016-11-01 00:00:00  (indice 7)\nDecision (alpha=0.05)  : RUPTURE SIGNIFICATIVE detectee\n=========================\n\n\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S12\nTaille de la serie    : 41\nStatistique T_max     : 3.5721\np-valeur (bootstrap)  : 0.6840\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n","truncated":false}}
%---
%[output:461714e6]
%   data: {"dataType":"warning","outputData":{"text":"Warning: Ignoring extra legend entries."}}
%---
%[output:91d850ad]
%   data: {"dataType":"text","outputData":{"text":"\n=== Resultats du SNHT ===\nVariable analysee     : BbsG_S13\nTaille de la serie    : 259\nStatistique T_max     : 10.2583\np-valeur (bootstrap)  : 0.0890\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n","truncated":false}}
%---
%[output:46584585]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAALoAAABwCAYAAACpfWojAAAAAXNSR0IArs4c6QAAH7xJREFUeF7tXQt4VcW1\/hMChJeURyA1PIIitKiIhgpXqxDkoVQRRdC2lIcBUcT4KaICYoi8FMSr2FtsecYHtP1EW\/Dztoo8KvK4nxYsrfjAkkgij5QgKPIK5PLPOeswmex9zj4n55zsJHu+L5DsPTN7Zs0\/a9asWbNWQllZWRm85FGghlMgwQN6DR9hr3uKAh7QPSDUCgp4QK8Vw+x10gO6h4FaQQEP6LVimL1OekD3MFArKOABvVYMs9fJGgX048eP4\/HHH8eaNWsqjOyKFSvQokULjB49Gl9\/\/XW591dccQWWLFmCd999F5MnT7Z817x5cw8t1ZgCNQro5jh88cUXCtgpKSkKyIcOHVJ\/P\/DAA7jzzjsrDNsf\/vAHvPjii1i2bBkuueQSSPlbbrkFjz32WDUeZq\/pNRboJSUlyMrKQnFxcQXgOgU64fHMM89g69ataqJ4XL36TpgaC3QC9Le\/\/S3mzJkT4N7CoT2gV1\/ARtpy1wM9Px+Qn4ICoH17ID0d6N3bvssUQShrjxs3rpzIIUA3ZXTJ54kukcLI\/eVcC3SCOy8PmD7dmogE+6hRQE5O+femXK6LG044urkZpXz+9NNPo0GDBu4fTa+FthRwJdAJ8sxMHydnEg7O\/5mWLy\/\/btkyH4e3ksv1nocCek7OeixbtgeDB9+qNDROU69ewVcYp\/V4+WJHAdcBneDu0OE8wAXEJgmYb\/RoYMMG35v164HDh7fj\/vvnIitrJpKSLq4g5oQC+tCh\/8Trr18WNrW56pgrS9iVeAViSgFXAV3n5BRLCPJQiZyfYCe3lxXALJOUVIjBg7\/B7Nn1LfXoF154odLMTJlyUgH9gQcOnVMzWnN0EZnkGwQ5VxP+eJw91GhV3XtXAT031yeTE0x79oQmCgG+caO9HG\/WICC1AiTr4vdlhQj99Yo5PM4eCdXiU8Y1QNdFFoohwbQqQhqZGOGSygqQkdbFb7M++fFEmHBHIz75XQN0clKKIU65uSnmsDyfBZskupijrxjm5ldAG+ySodTlAT0+QK3sV1wDdOGoTpd\/nQMTkNyYUhtDuZ7yvZ4yAVCBQ6XNhgTfG\/07Jjd3AnTWkeCvi9\/jt522PdSgFRYWgj\/VLbVp0wb8cWOKK9DX7jqEYYv+oegw+9aOuLdX2wBNBGwTJx1HTm4ikpKSAu8G1q2jgKr+IWr5q1\/1yN+Pfn8Sz8yph1kzEjB1WhmmTjtbjtZd\/OVTT53G\/vp1A+++P3UGRV8l4pKOfsT637AO1rXvYAkaNW5Uri16xQ3r1Sn3HbPt0u604nxQOZSU4tePAvhu6yocnH+HKt9sWC6aDX1S\/U6AT5o0Cdu2bXMjXoK2qUePHpg3b54rwR43oB\/49iRGLvsn5t3RWRFr0uufIW\/0ZWjdpL76mxyRXLnfz47g6RdLUb++7znTgNaNUFTHD0YCnKgZfZ7maW3LULTX93728ycxaOhpZA1tgMK9iepZ0csJip2npJ5GcYPzQM\/4SymSEhOwrX95wI6feAq\/mV8PqSdPo87eJKQOP4O8VSeQldIAhYmJSD19BnklJ3BZWuNyA586+TTSnkxQ75h3W93z9fIgd70\/95mSInw940a0um+xenJw4RhcOO0vqNM8TdnV\/OIXv1CASUtLqzZg58R84YUXQCvRnj17uq7dcQM6ufnUP+\/G6vu7oXH9Org7718Y+9M26PtjnxqvAw+BCN50IPXz8hx5f10fYAPpnHYG+okpNTQsuwFIfecs0BvYX2SUkcJ+Hb36k+rLAqMuPmfd\/BFHIPlAatpZ6O1IPX0W++sZ32CZHEC9M9pMXi6KJHLzkryHkTZrMxKSm2DfrIFoestDaNxzSADoVoCROc4mstnGoXCVgksmqAf0XYewaFMhlo68VA0IgZ7ZqXlAfCH+8tU\/ftYXxJYFVkBnWR1NdsOuSykyWUwzAxPoTuqSCSLok02Bv6wJ9CNr\/hs\/nPq2ekugN+zWX4kvdoAxuyxN8s+tKgU5P+4B3T8E5OghgU6ufG5TR44cWOethpB5NNFF5ac4w02oxSFTUmEhSmWTpANd8up1aRw9aa9Wzt8O1sVUWtoG0FcHDejqe3yvgV1pk\/x1kKOHA3S9u+yi2lT7f2Rhkv23leGaadymk5RmEzt27ECfPn3w8ccfo2HDhspuv6CgQFl9rlu3Dt26dVNFJJ\/VkHhA14AeTHQRzUiAq\/cG0kWoNSibbwLdbw8TQJLFSBAcxF2+BnTWrza1NkDfsmUrJvfs6dsIa2nl1q2YPLlnhcOldI29pmu2OlJUVJrhiC78tswnk3sT7P69eUDKItD\/+te\/YsKECeqzvHU1a9YsjBw5Ul0mMRMBKqD+9a9\/jQEDBgTyseyCBQswduxYfP7554F8HtCDLKChNqNSVPTp\/JtckHpxMebSq6c9jG70ZWcTYzZJVIK6vl6vK0gXbF+J+YFT9aKTzajIugJmu0WOQGceLk7k6sGATk7NjS4TuTwBzMsp5OTTpk3DjBkzwGuF9913Hw4fPqzy0Zqzf\/\/+2LdvH3bu3Gm72fQ4ugYPXb34x7FdAxtRE0E62AXwohsX23T9qJ6c0moymPXqp6+6LY3o4JmfYGXd\/LEzEWY+1kVNEVMkenRdvdhq4utqI8pkAkZkcztZ3HxvJbrw8km\/fv2Qm5uLnJwcdVOKtvdM7du3r8DRRXQZNGiQx9HD5XxyGYLl5DIyCS4Dy+f6bSA+v+mmbfjmmwctP0VDLSUHU6Q\/Z1BFzh8s6fbtKSnH0Ljx5Sq7tCUjo7kCb3LyViQn23832DdoDLZggXPzXqu6TKCLlGaz\/VCiCzk6u0+ub3J0+Yad7N6rVy8P6OGC2S4\/iTx79mzMnz9fcRNec+Mtn0cffRRPPPEEpkyZoopKHv4+ceLEwPPs7DfQtWu2yrN58wqMGzcAPXocx7Bh\/zq3QRocdjO7dfsT3nvv+nJtSUqageeeuyDsuq666igGDfKVi4b1opUIINsKAbM0UiaBrtGxAzo3nTpHlzqsZHSPo4cNA+sCJO7KlStx++234\/nnn1cXj3mDh64qfv7zn6tCnAyhng8fvhjNmt2GJUucHTtbWS9KWy666G689NIufPrpXY562a7dWTRvvhoTJ3bH8OHOvu+kYiug66pFgprcnZtUv+SkVP6i1bQDOr+tr56yglJ0odzO1TQ\/P1+5CnnooYdQWloKii4ck6+++krJ7ffee2+5VVfvjyejW4wuQZyenq7kQwKeV9WYSNRrrrkm7OdUgwWzPrS7dicTymzLrFlJ5zQV509Q9S788IcnMW5cfQwY4DvBlBRMhecE4DqHZb3mwYuFokmpGQl6NxwceUA3RpmyOjkH\/aQIN40G0OUzYqPOv0NdpA7Vlh\/8YDASE30KvJYtj+H3v38a8+b9rMIRtzhO4iS18hcTDaCzDjkZ5aloe79Mft56JpyvRD+vB3SNpsLJBQwkjhMRJZRIE4lthdO2SN1yH5UT1Op7rI+pso6O3A4Yuyni9nbHzdaFQOAOXwcJwaNvOu02o6Geh+tYKJy2SN0m0DmwGzduVMAONQnC4Z9WgNFtXKzqoralqjm7B3SLTRAHS9xI8LBCZF1dLtU3Tk6eOwWTuSFz0hbmsQKzOEni+1jK6Fbyud5fOSySZ3q75D4sT0XNVUc0MdR+vfrqq+oASSY2N7V5eXno3Lmz0r3rSa8z1N7C6bjEOl\/cOHqsO1JT6rfijAJ0qhd1zi3m+TrQ9ZWGNBHATp06VWmx3nvvPbUKcWV1AnSWo0aMeRctWoTs7GxLHzceR68pCIxTP4IBnUZhJtBpB6MDXQe26XSJtizdu3dXmi7h0tStB+PoHtDjNPC17TOVBbpwcXGPrYsZYrTFAyHuLyiqCNDnzp1bwd227qXM4+i1DYkx7m80gK43UT8R5V5HrBMpr19++eXK0tHj6EEGVXe6b7U5iTEeVPVulwsjoUE4MjrrF9HlTn8QBJrcDhkyBL\/61a\/U53VTWwE6LzCTg3\/44YfqPiw5vd1mNFLRRfDBNrjBd2XEm1E3OMmvbUC3mziU0QXozNOqVSu18ZQkWisRXd544w3FJHisv3DhwtoB9A4dOqibkbrloJ2loRBOVG1UDTJRlqPdCuVCqtnol1zUbbqqS2Q+luEhEFOTJk3UcTdXBRp3UWdOgy87dZ3eNvmWDKTZLl0tadUO0SaITTbbY1dGt7g0v6PTzu6dMIa77rpLaT5IO6s+yuRdvnw5Vq1apexMpi9Zgu0WoWW+LynBiqwsfP3xx+qMgumCCy4IcFCdVkL71atXB8LXkOYE+uLFi3H06FFVnu2ke76\/\/\/3vgXzBxk3owosZtFPq2LEjvvzyS8v2RLLCRatMwqFDh8rYSLGvkDg\/dJZPG2aCgKoo88TP5OgyQPrg6dEi2GCpiyoqAv2jjz5SRGXSQ7BILCHT3sP8poCX+UhwmTxcKjmgEqZFLhzocYzYPzFakuXVLCN2OHRBwfZJiBe9X2yrfIe00+mlrzhC14yMDAVE\/Vv6zR8roNtF22A7aISl01Dql\/MJ9rlTp07l2qW3X4zpZCzYFr3delm7cSMtabdEoLds2VIxCxlTaU9Vu91WootwIXKbq666KuCIU+dU5syyA7rJXfVJIo72hYsIwCjP2QFEP0k1HfVbAUmiWUj7nn32WdV0q0Mp07uuXka+a3UoJM90Ls9vmKKULqeOGTNGiQoyWezELk6ce+65BwlyFcpPeHMfJGMm9DVlYl6B4zdkkohpNCeZ\/k6ArsvSZjgbKfvkk0\/iqaeeUquMiEYybsQN203mQbcXrpPRRXRhR63EDVOsEcCHArqVi+ZYAl0Hsz4pOVmFc+vR6oTr6BaIUo5lmCRqhlw5E1CZlxj0qHZ6sC8roMtEtAO6PB8\/fjy2b9+OgwcPKq0IRTw9ffvtt2pD2aVLF8VJT506pURGJt4P5anmli1bypW5+OKLVV1vvfUWPvnkE\/U7\/edIOY4\/E\/+2Kvvggw8qHbxg5eTJk4E2EOjTp093L9DJ0e3kICG6lVYlFNBNjsNvhAP0YcMeRdeuq1REObkb2rLlP7Ft23j88Y9zlTj15pvbMWLEv9Gr1\/UoLm6Mzz77FP361cW8eZfZXq1jGyZN+p9z7uSmo2vXK\/D++18pR0HDhrXCyJG+K3kmNzJXHKGXrnkiSCgn6ya2kQBd99SlD43J4a3eyTPmDaesXo59c1LW\/AbLNW7cWI0LVwwmXZSsctHFlNGFM4oIYheVLRTQWU8oGd1KdLnzzscwYUIxPvhgBZYuvR633XZlYB5u2JCPESPW4bvvhuDWW5uisHATPvtsigK+yOhHjzZHWtoU\/O53p9C69eN4441stbEip50589VzS25bfPHFO\/jxj\/8Pzz47QS3FTPfd9wymTduNNWtaYPHiMygqei2w9MuegWAWOVXaLvK71Z4mmGgVTGPk1PciuevmzZsD+yfSmzI127l7927MnDlT3eBq27ZtOe7PcnYcvV69euqdVVmqLXXur3N0ripcKTZs2GC5Z6hyoIfSunBArbwvOQG6gF0nDje1dhyzc+cBOHDgXgwatB0TJw6x\/K5w8dLSNIwYsQfvvjs1kE\/XePA+aUrKW5g\/\/wJ1p7R58yM4fnyXAnVKyieB8C3ff38cq1f\/Gfv3H1DvOJhfftlGXY5u23Ypiou7ICPjEbWytGvXTm0khcPrWifRFdtpfkxRLhqqUX1Fcap1IeB0wzZuZKlulIkrgLTS2Jhc2lzpQrXHTnKIx\/OI9ejRbhzFE94SChblwsxD1800rAvmS515KJIwYADr5jec+DCXulnOSf5o08OrL7oUcA3Q6XKCgArmtsIqDwEZygMAFRjic8Up0CX6BSeRB\/Togq4qanMF0OX6WzBASR7+r3Nw8fNix9UlQICEagwH6LyKxxCQoSZSVQyc983wKOAKoBN8PNj76XVlOH22vCdd6c6sGYm49rqz+OD9xAr+z8dmJWLRkrMYWLcv8pGPtDPt8O7ZdaqolHvtFV8e\/m36T7cimeSjD3T6UZdUNzERSeLC2iGtnW4uHVbn6mxuDQYQV6DbBQKgSJI7\/wSWbi7Cf7VNRnqrJsrY6Jc\/uBGFiV+hzdl2SBuxDnMXnMJzcxIw5v4jyhmmBAt4NLueetereRcU1SlA6qk0vL33Q5Vn5B2N8NqfTuKXg+ur\/xfMq4ttsxKVn\/M2Z8\/itW9OWgKH+UaNO4SB17fAph2nfXkOFaDBRyvRqv\/d5Zz6B0NedXbsH8mMcmswgLgBPZjvRQI9a+o3GPSb7Xju5lYY0K0d6tdPRkajTopDqzR6GXr8bil6Tv4LRmV9jdatW6s8TINuSsLq\/y1FRqP+Kj8jW7Qp\/QL76iejqG8C0taWKTO\/9D3nnIzmAkVP9VF36sn5\/3FibbnxHJTMVaEARTNHI3XyIuzvvAnX7h6pnjEllBSgY0pvrA\/q7vd8laLhqG6O\/SMBuZuDAcQN6MECAXBDifWZ+FvJp2jVuA7q1PGFdSF3DqTM9SpP2pNLceaJaYE8Kl\/f5UhbO+p8VAx9lDKXAetHA\/J\/bg6Qc959btoZOo44nwLfzGWU3OlAQhlQVj70SzrSsSeY616tvmioESMBXVWUcXNf4wp0O\/\/oyslnDlmu6aBZG67Ry4CcXCBvlA+AkvLTKz7TR5nlRuYBG6k+OQdcAXAoJDDfyOVAhz0e0EPRyv\/eAzqAYIEAqBkZvXE5CrPGKpKVtilV\/ycVng\/YVbr7pwqs6lnO9EAeLB8FOhxFb3+sdGNQSpc8AWzohaSOH1QAunyn4jimA7nnQle3PxevPW8kkl7pFwgkIHc2483RrZyEykEeD3doPejUv41+GMS+BzPeE9qYl65Nc2lxSGXlZczhPIlptrhy9KCBADKBV17xhR2c3HNyQDZfudVnRMRnGzJzkN47HysH\/Mj3d34+0kevx8o5+22JRL+Mixe3wZgxhcjKKlR+Gvm\/1BnYAxg15OfuQTpjl\/YGtgwoHxDAQVDrQG3R4nKmT0X9EjRNfp0CXfdOxkbKaSaP8O0mioBajP7MC9jiJ4f11XqghwoEQH04RZhgOms9j5yS8tTTTocu+ZlH9OFO9OhSjnr9yp6MxhLoBNzAgQOVsRzd\/ImphW6fLxabVj7SnbBQCf1CDZY4bDLLyYriAd1PmVCBACjCEIjBwK42rsoU1XeKGgzkrE8AztNRyRsq\/DqBzrI8ZOL\/lTkwCgV0PdhvMBfvdv7NKTLoXFq4Ld3+EZgS4oU0MzmxLn5wItAVBp9RF15cXAyaCovtiym6CNhN\/5W1nqM74R7MI5yaIDZPSiWUOfMRrHZ5CG5GoyBA+bvUE6puvZyTCBpO+hQK6BKIL1RAPVN00WMT0TpTRBf9MjQdDgmXD8bR2UZeqqaZbWpqqrp8w+uMtIHn1TwmK6Bb+a+s9UAPN+IFrRTvvvtvKqpFRsZV6MBAQ4DiNJ980kP9\/vDDC3Do0M3lokjv2bMHn38+RUWtoOlup04rzpkLl7fYM8uVlp5R1\/omTGiM8eO7qLrt3Lo5AbeeJxTQhaOzTDDZ3wroEkiLZsRM5OJWDox0lxfMK96MpZ0C2MGDB+Odd95R5rbk7sOHD7fk6HZyfai+hku7aOaPy2aUxK9MxAvdyeillx7E0KEpigbvv\/8++vcfgIYNG6i\/eTdUf7Zp0ybs2pWKbdsaWEbWoJ9B3axWtBhONmhOByFagx9K6\/L222+rvsslGbZPnBjxd7vL7\/o70ovMgZx87dq1aNq0KX7yk59U4Oi6ma\/QQb+x5cagunEBugkKEioaES\/EnbSdtiDUdzio5Ip33HEHHnnkkXI+CcXLr1XIQqcglyXfrcu52Q9ekn\/55ZfRrFkz8FIFI1yE46k4WpM6HPo6zVslQI9FxAurDof6jvhpt3IJHa1oFm4efKcgcZrPzX2NO9BDRZmINLSLORhOvmMHdL2uykazcPPgOwWw03xu7mtcge40yoRsBkMF67ITXZx+Jx7RLNw8+E4B7DSfm\/saN6CHE2WChA0nEoYuR4bznXhEs3Dz4DsFsNN8bu5rXIButUuPRcSLSL7DQYxlNAs3D75TADvN5+a+xgXoTglVE\/NFa\/BDqRed2rqQxtE26hLVZbT6GgsceECPBVW1OqM1+G4y6tKDAnCzLhGpdR+eTi0pY0z+QPUe0GNM6VgC3Q1GXfqpqwf0GIPJzdWHAnomMpVJMm8tBbue50ajLhGBqo3oott1EDRODPGjBS4rZ6R2dYvxEfXfdq7yotWuaNUTCugd0CEA9GCXOdxo1CU0qhZmutnZ2WXiBpjqNtPVXLQG3K4ep0B3mi\/W7Q23\/lBAF47OesMFelUZdVXLixf0vWhnhBPMq6y4Ur700ktBF8Y08KftCJ+LDbTdkqb7OecA0\/jI9GtOM1FZXSQggfg6FPfGBBEPlWiOKr9zsur107aaB0v6BQQ5EdVBa4oGQhMTqHrd4ryUPsJnzJihqps2bRp27NgRoAdtutneyho6hdK6xNOoy9TcyM2jUJM6XCYRzfwJgwcPLrOLqOAE6GwMy8tGRPTj5DYSjUGPOMHduB3QxY+5XOuyiuggE0IXXfhtGmXRYaYAm+0ynd7bbZaCOdE3y5hApw910we7HlmDER9Ih8oCPZqDbldXjTbqqizQTef4AkQdEE6BLpxW516m2akV0Dlw5Kp6xA4rN856ZA+dq+teYPXYmqzXCUfnBJMQ5LKySJvogbe6AL2yk6lGc\/RoAl1EFF6ukIBREkHCFHHswo9069ZNrTB6XB8Rg2QggwXJkjzmya1+417aJKKLB3Qf1VwN9MrK6NEEOk\/3dNvtYLK8CXQSmeKLlR9zq2BjdtxLv4hBkSRYmzygl6eiq4EeSutiysIEIjmiXVwfK9FF58Yih5sR6VhOAoXpYodw91Ac3QSoiCZW7TflZTMMjT5gepQ+s+0e0KsR0BnDyNSj60u7Li9zOacqkhwyHKCL\/MqLupS5e\/fuXSEEiC57y4Xe6667Tl0PM903sB0MGsvIx\/pGWt+8ys0gXf4WLY4TrYsZRtKq7ZUF+nIAGzWsjOSl78oKylVY3tUcPViwriqkWY35tN3gE+T0LJmj9TRXuT4FfJFXz6dgp6JWhBJfLH369FGBe+mThQoB3vTnJF+3bh24l2GiKpT5opE8oEeDitW0DqvBp\/M8cnId5NI9gp0xoHXOHuxU1OpOq36CLGHR9RVODpqoThTwR4O8HtCjQcVqWofV4NOXr8m19e6Z74MBXVS3LK\/vncjJeXjFgywe5DGY7+HDh9VnqPvv378\/9u3bh507d0ZNx+8B3T+K+sWIeNrThDNHoh2doqioCJMmTQKD0dJJPhO5thU3l3aaQGcdPPwiqCVxj0TfKwycywC6dFGx3u9SjL7jDxw4gMzMTLz55pu4+uqrceTIEfXs2muvxapVq3DzzTdj7969gXzh0Mgur9lXN0W\/iJuZLuVGq+txcp2NAOMA9O3bV51unjlzBt999x0aNWqkIlvofzOYq7zbubMFunYtCfzN\/MnJvgAB4abaFp0iXPqEm99N0S\/iBnRyc2pFzAvPYqAv3J6ToUVGBrY3bYqGBw7g6uPHwSCv+5OTsblePdz8n\/8oenMZpv+RgQNvQmrqCfzoR\/tx440HlHOjiy66KNwxUfmlDbUhOkVEBAqjkNuiX8QV6HRaxCWYiYZWdG0hqj6CrF9RES7p2xeFSUkobtQoQNaUY8fU36knTmDav\/+NriUl6p4nddwPNL4M3Y99hzUvtsD+\/ckYlQMsi1BH52YZMwyMuSKr22jpKqDf\/vALqH\/PHOQXpCNpZqHP+X5vIKljIVKPpwJ5Bbjrrl3o1u0ItmzZojj31GuuQcvu3YGCAiTVqYNRlH8j9BDqtsFxBWIjbITbaBlXoAcTXUQ+\/uCDIjD8OZ2E0sHoiRM9cPp0GzRpssoX2cIicUIkFfomxsQhQ9TGL5LktsGJpA+RlNHvgIqbaNYTbiQN\/dtuo2XcgB5qM0oiRUPjUZmdvtsGJxLQRrOMB\/QIqamrF91on10TgM4+LFy4MGA6wQMh6s2ZRKWrm3yI7p2XV7Kzs9VJKu2ZxFSDakjWIe40RKdPs2i50CKm1PrhldtoGTeOHuHciGsxq8GREOxOGmIVSYMRM5ymSMpzO6JvSdgHCcFideXtyiuvxPbt2xWoRUwR0YX+0OfOnYucnBz1Tlz+WQGdVqJMVCbongBEXVwrgR5uEAC7g6VYHzhZDQ5DzUzXoj0GA21ZWcW3DCnjNEVSnm3TI4Pox\/86vaQN5OpMwuV1ji7xkKZOnaqALqKLFdCPHTsWiKbB+kyuXuuAHs0gAMEOnJyCKVi+msLRxX7FKvqF3n8JD3Pbbbcpx\/86RydnFj+WrE+4t6wY6f5lxMoSlHlrHdBNYJEA8QgCEAnw3TY4kfZBN9Qy3c+99NJLSobXL5rTnMCU0fltmknTRkZs8nlTi3YzN9xwg7q6qF8653PdZNpttIy7jB7KOT83PVYHS3bP7ThKpCCpLtEpIulfPMvUaqA7cc7vAT2ecIzdt2ot0J065yfprQ6W7J5H05ml2wYndjCMfc1uo2VcRJdwnPNzCCINAlDZ4XPb4FS2P1VZ3m20jDnQrVRcsQgCEI1BddvgRKNPTurwTACcUKkG5amtQLcbQs8EoAaBW+9KTQC6ZwJgDc6Yiy7VaU5YHhj5b+Y76YeVGXwYFgCWri5ClU8HwB9JngmAB\/SQWLU0AThXyqEFACwsABCGBUBE5dk2\/f6pZwLgAT0ioNPPCn+cJLdwdM8EoOJoeaKLsexX95NRnaOza54JgG+APaDXMKA7WXnikcdtG3sP6B7QY4J7twH9\/wGkHt1k4uC76AAAAABJRU5ErkJggg==","height":112,"width":186}}
%---
%[output:85743350]
%   data: {"dataType":"warning","outputData":{"text":"Warning: The assignment added rows to the table, but did not assign values to all of the table's existing variables. Those variables are extended with rows containing default values."}}
%---
%[output:831dadec]
%   data: {"dataType":"warning","outputData":{"text":"Warning: The assignment added rows to the table, but did not assign values to all of the table's existing variables. Those variables are extended with rows containing default values."}}
%---
%[output:7e65cdef]
%   data: {"dataType":"warning","outputData":{"text":"Warning: The assignment added rows to the table, but did not assign values to all of the table's existing variables. Those variables are extended with rows containing default values."}}
%---
%[output:92a15062]
%   data: {"dataType":"warning","outputData":{"text":"Warning: The assignment added rows to the table, but did not assign values to all of the table's existing variables. Those variables are extended with rows containing default values."}}
%---
%[output:1dc3897b]
%   data: {"dataType":"warning","outputData":{"text":"Warning: The assignment added rows to the table, but did not assign values to all of the table's existing variables. Those variables are extended with rows containing default values."}}
%---
%[output:36041524]
%   data: {"dataType":"text","outputData":{"text":"\n=== Resultats du SNHT ===\nVariable analysee     : abs637_merge\nTaille de la serie    : 231\nStatistique T_max     : 9.5862\np-valeur (bootstrap)  : 0.1250\nDecision (alpha=0.05)  : Pas de rupture significative\n=========================\n\n","truncated":false}}
%---
%[output:0711ffbc]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAALoAAABwCAYAAACpfWojAAAAAXNSR0IArs4c6QAAHa5JREFUeF7tXQl4VEW2PiHNJDCgCLJIwqZsTwRR\/AyLDosPmHGUUVxQUZFBEB8oKossoiyCgjKCy4AiMvkU0ZnB9wYVdVhkFfBTVkXFZQJJBAYBlSEESMjzr85pTlfu2rc76U7f+r58kNxazj3131Onqs6SUlJSUkJ+8TlQyTmQ4gO9ks+w\/3qKAz7QfSAkBQd8oCfFNPsv6QPdx0BScMAHelJMs\/+SPtB9DCQFB3ygJ8U0+y+ZNEA\/fvw4jR07lt5+++0ys\/76669TnTp1aODAgfT999+HPb\/44otpwYIFtHz5cho3bpzhs9q1a\/tIinMOJA3Q9Xn4+uuvFbDr1q2rgHzo0CH1+3333Uf9+vUrM21vvvkmPffcc7Rw4UJq0aIFcftrr72WHn744TifZp+8pAT64cOHadCgQXTw4MEywHUKdEBnxowZtGnTJvWh+FI9vj+mpAQ6APriiy\/SE088EZLeLKF9oMc3YCOlLumADhUEuvY999wTpnIw0HUdnev5qkukEIuPdkkFdF0vl+qGE4mub0ahnz\/55JNUrVq1+JhNnwpTDiQN0I30cskVJ0CXm9FIMZWTQ8Q\/e\/YQNWlC1LQpUbdukfbot3PCgaQBOjaNt912G+EosWPHjmV4E2ugA9zZ2USTJhlPC8B+111Ejz3mZNr8Om45kHRAN2IQNqWXXnqp4Tl6w4YN1cnMli1bwo4X3TAaIO\/ePSjJUViC41+Uv\/wl\/NnChb6Ed8NfJ3U9Af3YySL6Y\/bntPyLw2qsgZ3Oo1k3tXYybtLUAbibNTsDcDMQo97AgUSrVwfrfvihD\/ZogsQT0OetyaWv\/31MgfvA0RPU54VtNLBTQxratVE0aUzYvqQkh1oCkNsVSH6AHdL+X\/+yq+0\/d8oBT0DXBxn5ty+pRb1f+0AvZczkyUGd3C1oGexo6+vsTqFsXS9qQIdEH7DwM3rqxlbUtmENNerew4VUdLqEzjv7V+r3q3ulKj01o1EJLV95OjpvEKe95O+tQi2apyjqlv2z2NWpCiQ6eIVScLLY8RtWrVKFAqnBMbn8Z9MS+vesG2n\/yQAVdB5MNbre6bi\/iq6YmZlJ+IlG8Qz0FV8copvmbyewd0DHhvTMzUEdHSAftvgLuvC8X9OQK4PEdu1QjfJzUxTQ13x6vAz9RUVFVFBQQNWrV6dAIKCe978ujfJyq1Bmo9O06P9ORPTORv1G1JHWyKrfzRuqUP\/r003f1Wx87vPq39Sh\/d9XpUX\/W0hZXRwIhUN7qNqni6lerz9SoG5wl1t8OJ++n\/pbOtX3CRo\/ax59vGNXNF673PrIysqip556Kipg9wR0SPFbX95BRcUl9EDPpvTSmlzKHngR1a+ZRuu\/+VGdNNRPOVuBdNk\/T1Of3wVCJw87vigqw7ATJwrpwIEDVL9+fUpLS1fPO1xUNbQKGLVBHe6Xx9E7Nuo3GrNl1e\/M6VVoxvRUenh8MY0Z7wCopQRxn5MmNqR\/LKlOc18qpptvs29f9OUa+s+TPem8SR9StTbBQ3lI88PZD1Fe3xfo9nvuV6DJyMiIxqvHvI\/NmzfTnDlzTI+D3RLgCeh\/27KfHvrrV\/TeiEupWZ1q6gRm8BWZ9N\/\/VUeBnE8QQFRW5+ASDOmMwhKaJTYTXlxcRKmpgdBzXgXM+sDfN38UXOaxUqBffYwTJ04oAy5YKqalpYVWCTM60IdOq9nvOr38Pli5mCY5Dv4vVymjfvfknFbSHOX+0afUjyySZ5KP+dtyqfnlTdWJDQP9p7efob29plD\/gXcbggaqJM8TLrDiZU9gd+9RrkDv99I2Wv7lkbAxf9\/mXHp1UFt1pMbnxmZEAZgMCKM6ds+dvCz6QElJyaFAaoBOFWWWGTMa4zCo7d4H9azq6O\/E9FcN5NHC7Fx6ZEIn2rAuXA+X9MuNLyS6FdB5s6yPGQ+b4LgCOvTz+evz6JUBbRSvING7t6ytTl0g0dduKaTTPwdVEKclEMijoqLobEDkmOgXxU3fkbRx+p5u64GWRo1+Q7m5ay3fQQe6VF3krTAuqXBuj4KjT7SDZGfpjqNQ\/J2LkdGbbhgn3wkmF9u2baMePXrQ9u3b1b4LNv979uxRFqOrVq2i9u3bqyZcT7aPO6BP+Mc3tHRYe6qRlhqmuoBobEgH3JBuK9n1SQfT7VYDt0BB\/Uj6Xbx4E40b1zEieuRNqBt6zdo5pYXP33kzmtPlIRowZmpIdZGXWLr0BtAhpFBkDDcA\/YMPPqDhw4erZ\/DYmjZtGg0YMEA5ougFQGVQP\/\/889S7d+9QPbR99tlnafDgwbR79+5QvbgFujxSBJGj\/\/5VaDPqZmIra11ITEhOGGyx3mz3rvKG1Oklk1WfUF+WT7qdRu4+LwR0BrMZXby\/klLdCuiQ1LAjQoGUB4Dh2AJJPnHiRJo6dSrBJfHee++lI0eCqi4sQXv16kX79u2jnTt3ltk\/xJVEB8FQX26ev0MR\/9fB7dRG1C9nOMB7FSdgl4Zfbi+ZrHiug4Z1czNd3Oi5keoCG6GePXvS5MmT6bHHHlNeVrDbR2nSpEkZic6qS58+fRJLolc0oNmJAnSwEzOYzROLv0svIl5y4SR96623hqwYrep7fUepCtSte4zS039H0Ld1em++eQwdPDiTCgs7KhVr3rwTtGzZmJAzt9SH3dKrA531c7MVgyW6tLfRJTrzxUx379q1qw90r+BBezB4+vTpNGvWLCVJ4B4H76AxY8bQI488QuPHj1fDyDpsk44llTdm+NvIkSMN60eDTvQhwY7fAeTmzdfT0aNHqXHjrrRu3V7avz940Vajxg+0bl2AvvrqA8rJyVFeUEz3LbfcoiSoW3qN1ICU0oMb3XiMPwJ9RTEDOmiTEp15ZqSj+xI9CogCYxcvXkx9+\/al2bNnK4dleP6w9IYExQboxhtvpFGjRikAwS4d7fCR6PWNbNa9kml2nId+Gzc+TXfcUUxHj44KW214TNDYtGlTpRK4pdcI6JIWtoWH6gSgo+hqjRnQUVeuMLyKgk7o7VhR8cEizMiDDz5IuPmF6oJ52bt3r9Lbhw4dWmbljTsd3evkR6u9BAIADxc3FDC0c+fOISdolo4S6Fb1o0Wf7AcSftq09VSrVi1q3boa7dq1jF577W5DevFHuepAKrql1ww08oiR6YsXBxAf6AbIg67OyzxL9ngGuht6OfAS7yns3s\/ow7QCDd+MslsfNs3sEBKLj9xpnz7QNU6xJOegQ3aqiJFEd6sKOJ0so3pu6JWSnM+q7d7PLdC9vEss2\/pAF9wFaLC7l\/q03eZSB7pd\/WhOpht6Ma7RJi8Seo1AI21cjN6xoiW7D\/TSWdE3QPgzh5\/AqQpfYOjO0DrQ9c2UmfO0V8C7pZeDLMlx+ahU9uWEXiPQGOnncizdBADPJE3sS4uVBn9H4dB8fBKDE7DXXntNXSBxaBFsarOzs6lVq1bq7F0W2acPdK+IS8L2VkDH8aLUydn9Twc6+lizZk0IzAzYCRMmqBOrlStXhk6ynAAd7XAqhrrz58+n+++\/Pyw+jg\/0JASq11e2AjrsYnSg4zbXyKgLkpgBKmmCLctll12mToNYSkPtspLoPtC9zqrfvgwHogF0dCpvQaWawUZbOPqE1IeqwkCfOXNmmVDdMsKZL9F9wEaNA9ECuiRI3ohin8DWidDX27ZtqywdE16iy6D68suO2sw46CjaOpyDIeO2Cs8HCDSKBSl5xTfENWsOpmHDaiurSv3c3Eh1YWMtPsaVprYS6PgAEGcet55QZ3Cbi9tPfTOaEKpLPATB94F+5rtzA3SoFuBdz54LFNDNit2pC9rxiY9ub44xHnjggfgCerNmzUqkhZ+ZRSAzRBpG8ZEe7EvwFcPCDnHH2dJOHkexXoY2uJZHqVmzpmIWVgUYYcEAC4ZZZp4rkjYeSxpnsQ20nAT9WEzXD520kZaG+vtL3pk9Y8EAoyycTuD408o7h4ELqWiWZECOhbsElLPOOisk0SWvOnXqRBs3blS6M044UOrVa0h9+syljRtfpsLCn9XfDh78mvr3X0i5uVvonXeCaWys5s2ML0b0uF0Ooy3IUjZu3FjCwTc5jw+C4cNKDiDAZYyeukSX6EyUnDyZDQIvyX3hGAlA\/\/TTT1VMQxSZYoVzBennw\/qY\/BGhHhjOHw+W7qVLl4biJLJTgMxThPdjwyJe7vU2bE+Sl5en6OMULvK9QCtH2AXvJL\/kRDFfO3TooIAoxzLyznECdNABQynJQ+6f7xHwzi1btlR2Pt988406FWGJLo3YeC5Ai6Qbbe3mjRMnWNETSVjtqAP90KFDJXgZSBsZaFO345ZfpBnQdekqPxIOpD937lx6+eWXVXeYdEyqGUDkjaceiN8ISMx0pu\/pp59W4xhdHunRc2UbHleuSPoqJaUZxtAnRqoTd999t9JT+WMxm0R9RWCe6\/sgrsf81VUXWGliDF4NRowYoT4uHA9CsvMztu6Uur2erobNnx999FGaMmWK0r3RrxRe7FFkRk9cAB2qC4g2UjfwdyPA2wHdKARzLIEuwSw\/SNDOkltmo8MHadUGzzgrhj6JuqOBzFon46cbAZ0\/RDtpZSfRrYDOgNSz75WUlNCQIUNo\/\/79tGvXLnUigtAfUDV5\/vEvfsfHIMsFF1xA+FiwInBdhBDB0eGFF15I11xzTej\/MD47efJkWL+\/+lUwUpubkp+fT6NHj459XBeeDKNTFTug6xOBF4wG0AE+XjWsJLoZQ1lvBTjhnIHJ03MW6dJRX3G4b3nyBCEBvVTGXy8PoDdu3DjMHJklsy7RoX4BNAgKBMBzSUlJCf2O\/6PozyUv+Zlsp\/Na74d\/dwNyrhvVSF1SR2cpx2Ayy7pmB3T0Y6ej86Q4VV0i1dFlXHPE8WNdniUf0yH15gULVtLixS2pS5cutH37T\/Tdd9\/RFVcU0XPPXUZz5wZTLULtYv3daE9j9SHaSXQnoHCjo0M1bNOmjZK8kMpmEh2SF88ef\/xxJQgaNWoUktQ33HBDmJSWEh1SHP1+9NFHof0c6IOODyEQiUQHD6Iae9Hq1AWDGRkNOQE6g10ujdjU2klMKxBIY6ZIT13kCqXrxLNmLaGlSy+hmjUP0caN99ChQ1vUiRAifNWq1Z4yMsbTq6+mUuPGj1F+\/iKFRyenOLoqFw2gyxXF7tRF0ih5iI3sW2+9FfpwWZeWJzZGpy5Geys7epx8vLGs4ykkXSwJK+++YcwE9zIY1Fk5HnA4CtTz8w6V9yxFPp4P9F8iVTHInQTqZ1bDU94He+TAK++WPtDVOb69JDeaGIDdaWCi8p5Yf7xwDsQU6JwIYNC51Qh5qjKKS2j5afsQyOU5SRvWVVHhKCZMdE\/XolerKDWny5Vl2xoF5dffC5tZ\/PjFGQe8bE49A11G6pr+h+ahtC6cCKBV\/er0xvUtKT81hRqcOk0rDhaE3qq4uLg08H81GtKgJuVVqUINThVT9uFC2zeXbRFm2k2RbV+cU506dCyirM7OgK6PO+GBNJo2OzxBQeDHvVRz6xthQfmNQM5Hfm5oT+a6Xo4bPQHdKvaiSgRAROc2OStsbt7ddzT0+4kTJ1WEVVyR33T+uaGPQdYxm1jZNi3N3YWEbDtt3Nk05U9ls284HXfKqOr06NNnPl60C3y7nmr8+ZqwoPx6fx++MpMGPT4voYLzV+RH5jUxgCegQ5qbRdMF0LvWTqfTtYNhoyHNjQokZGpqKu2vGkwQYFVXb89tI5mA0LhDqlCDl5xJcx4nbNzuRBkrTlN+6hn6Ua\/J7rWEePycfULSiCi3y0b0pBEbCqN28xcJDxKpjdcjWc9AN42PjlBsicBJLDulGSIiITfQIo\/qf5mhViO9IMGKWddeJy4SWhO5jVd+xQzoyCFbmig5ZvwN5OVRkYOsZZb1EAwfzuilWZytiJX9qP8XZVJgWh4FBuVRYWnadVkHXZqlCvU6cWZ0SocIdnaweif9Ek7GeoQVJNvyQMWEFSfMqLlYGf5Fe9K98ssz0M1UFwjKWAMdzASYnIxjWg\/LzppSsDuYHdnPb+\/dRF26ZFLz5nk0rmPHEB2yTjwDXffXZAcKmE0gdiKsEXXPIrAIH9Mbb7yhLF4jsUx0wOYyVSoU6JUlEUAk5+F8Q+r0HH3\/n26hgo3B2OH1Rv6dPqOMMCOwSCbfyNGDY49D8sKC0UgisxkEpPQnn3xi6QxiBHTdo8iIdkkb04B6cJqG\/TtMC9gQDvR069ZN2eKwbwFoj2acF08SHYRXhkQAbkHLN6kDBkRuBrBixv\/QkBffN92M8oqI1cFMz\/\/222\/pnHPOUf6YHGcFEWthN86xGhmoaoNcKqUZmJCSHI6PQ29z5DMGKupKLyerqLoS8DIqGdMGm3yY9sqQGPi\/jHqMdDAocBaRDthIASOtQ90KBs9AdztgvNbHpRFsXewkNIdyw0VRpLYuJ3ZvpvfG\/J4e2nGWKdB5j2Ol54OXursirDLh2MLRsRiYAAm7DUqJznmG0JeR9NbVG9SRHwwsFqHLwy2yatWq9PPPP9N1112nLCClTTwkNfKcLlmyRAUrwkWZzInE\/cIDig0BQZOktVIBvaKyWGDc0aNf+CXHzgjKzDxFGzb0UpKSdUNsPLOy\/kyffHIRvfdeoTLX5YmMJBuFnc4p9zhmer4EnZTozzzzTCiJlhF4MbaMv6JLVTxjyS4jcgF4nGSLN7qvvPKKUkM+\/vhjZQoMxw7ci8Aq0iguJkflgp7PsSXNJLoUinb8shOgcSXRKyqLhT7u2LHzaPXqJiobxdatW6hdu3aKjwUFc2nRosEEX1Gv2Si8ThzokScmABWyQkM9gLvi559\/riQtm9nC3h6OK1JKSh9R\/J0\/WKlf62bNevi4ZcuWUffu3ZVXEtIp5ubmqlSL7EMLGlBAB8d54fBz0rnHSEdHO9bvK7XqAkZURBYLu3H1bBiRZKOIBtDtpFh5PDcDupHTt6RH6t+Q6FapHOVH7SSoqtF7x5VE1wmsqCwWTscFvZFmo6gsQPfyMenhS\/RoE5VWdZEv5iYrhFFwf7fpT3hsN+N6yUbhA93dJ+KVX3Ep0d1khWCpihMFrwm43IzrNRuF14lzB5PEr+2VX3EHdDdZIXjnH40sFm7GBWy8ZqPwOnGJD113b+CVX3EFdHmKwGwojywWbseNRjYKq4lDNoo1MEsoLV4uptzBKX5rVyqgxy+bo0+Z2cQB5LgclFlPcJGFiyrp02qWsdlsQ4dVb9u2bdSjRw917IgjQE5wi1vIVatWqeNBFK4X\/beOvEcf6JHzrkJbGk0cbmchybXUPopOgB2xRPk2Vr+Kx8bY6ogO4\/EtqG6rIi0ecV4tb0srlElicB\/o8TITLukwmjg4aVtFIpDPrYDOgVVBEi6BOKweJPnEiRNp6tSp6iIGl0tHjhxRlOMyqVevXrRv3z7auXNn3DmE+EB3CbB4qR4J0KWVpZHqAvtwREGWG2U2AYB9ii7RWXVhi0d8EEkr0fWNV3ka2xsFKzUDqlyazULpxQvIQYdboOsWlmZWhGa6O0wEfKAbIMAoomt5Z7pwCnSn9eId6F50dH43ebUuPYyMdHRfoptIHAkUqxiKrBPCmu3o0aMhBwD8ffjw4aobPTks2zDIOOioB\/ctPe45u3PxUi2zVkAnZYkJO2oYIWGS2aZa9s9BR9kK0Wy10qWkUURf9sbh0NEc3BS0QSdGgX6MEw2Mh1DMHJxf2s5AD4cJMG9IIcmzs4Ocl5tUK7tw\/bgU7wXVBWau+D8M0kADbNeLiopCobUR+xx6+9ChQw3DhVekoIiZjm63\/DsBOhgDgLHlGZ+Jw9STszXIjBQ6WCTQOc45OxQYRZOV2RcY3Bh71KhRKjOEjKaLQJkyvLKZdZxVkH29jfyIAHRs8PQY7Zx5A6D74YcflNGabiTGkh0gR8Fpy113VSTMKn7suAY6Z0DQVQsJCKdA52xoUrqyCaku+Y1CVsuMHkZhnvl2FfV4LPQro8TKqLRGerYOdJkYQKdJplvRgV7xsIo\/CpIG6JxT6eDBg0o6y7jnVkBnFzGoO7gQwQoj8\/5Ir3b0Y5RES1cF9NtaI7VL0geTVR\/o3j6emAHdrmMnqks0JTrrmE50eV3twrtAfUGcc84SYZbJwmo6pEOC1Ht9oHsDsZPWdni068PU1sXJqYsEFOur8oLCCdCN9HA9Yx1UDU4kJtUOlu52El0HKKsmRvTrhv16mhrJcJnFj\/cQTHt5SHR59Cs9gfB3FDYH4JMYq0zOrVq1CjktM2gqKlmyEWhjBnQeTD9Hl0u71JexnGPXDnCbJbjizaKeYY7H4LAHq1evDlMv5CaTHWevvPJKWrdunbrBkyESQEe9evVUGAfpvS43r+z9IvVvvK\/TUxc9zSRo0mmPFOh86qJPtm7rgomHbyeDWfp24r2Rz5TNlp0A3S6Ts53EjPXzmAM91i+QrP2bTRxn3dD5ov9dAlsPIgRbFqQnx4mODC1hJdF9oCcrEmP83l6BDvKMTqCwWrHRFk60pLc\/gI64KnpqRj0Pk+4AHWNWOOq+wiW6PJEoT\/MAR9yJ40rRALp8PXkjCnWud+\/exKc9bdu2VTFUfIkeISCkOxm6mD59Os2aNUvFQ0FBkBrcvDVo0CDCEeK3WSAQIPzYFbOsFpwwFrlOEeCeC25B4Whhp7p8WBppCaEmUJDEFsGBENZtxYoVdPnll6vwF7iZhhRHwVgI1YE6CDiEAjref\/99uuOOO1SaRNR\/5513COkWI02baMeTSJ57TbDrycMIUolDmskgNNiQchLX1q1b05133kl5eQFasqRGKcN\/VB9AQUGBcgAwAwzaZGYWhfjipI3OxFi1qVWrlgoHZ1VkIttIJtdvU5YDFRLuAkA387bnpblVqyfo4ov\/QDNmpCvQSvC2b\/8TffZZHdqyJWgTzaVdu6C0gc3H+vVnwJ6RUUR16x6j9PQ0QjqXuXPLZqrIz6+qxsApRb9+x5W3zrvvHqM2bWpQeno6ZWXZZ7dAstgDBw5Q\/fr1VRpxLrJvXMmjP6vCPEAoNkhXv0TOgQrNeOEE6CUlqygnp+kvy+YRGjHiR\/Wmc+bUoj17Uuicc36iMWOOh4FJSn7+MNAmL68qFRcXUU5OSqj+4sX7DDl3\/vmIXGhc5Aqxdm1uWKVNm4LABW1r1wbH2bcvHMybNwc\/2B07jtpKdK8bqMhhUflaeuVlzFQXJmzYsGHUoUOHMpyHSoGzXqg2uPV0Upy2wceCsmFDQKlIRUUrqXnz5mqcRYuC0h4pz\/v3P6MWof7kyd1UhjqU9PRNKtA\/Yp9zYcOqrKxCatq0qfpxItEjXW6d8CRZ6lQo0K02o4monwLYKIGAfUpEbOzw4wM9nAN69F1+qkfhdfuBVijQQaw8XtQlV2XOo+kk56XXyXELhniun\/BAj2fmVjRtiQ500I\/IvGxqAVc8jsjLdybSRITtnPjCCc7YsLuXGS3QB8dXZ+cROKeMHTtWXWSZ2dd45aUnHb2igRTv4xtNDvYH7FBhR79RogHeQ9i1xXOzRAVWfWDbwVsPaU+jmxwA4Jdccglt3bpVBfZnMwRWXW6\/\/fZQdgs9\/rkOdFiVouhZLnRXwIRPBFBewf\/djKMbfEUr2D9sViZNcgJTopKSsvVSymZ5NO3MqD0qW\/UB2thlD0Bnh2rdJh\/9QKqjsJSXEv3qq69WGTTYhoZVFyOJfuzYMcMsFzL0dMJL9PIK\/u92nFgF+080ic5AtzIiA9g5gNL111+vbmalRJf5kWSOIl4x+PRKenbpX2\/CA93ohcoj+D\/fAfTt25dmz56tTHr1211JWzIG+5cSHbyQKyJ+nzdvntLhOauFmY6OujCrhuM12\/DDswvm1VdddZXKrcQ6OupylotKp7qYAcoqxrnXmOh+sH9n6lO81KpUEt1NEH4vQHczjh\/sPz6gXmmA7iYIP1hvBHQzAzOjFYP1QSvDND\/Yf3yAHFRUCqC7CcLvJfi\/m3HA3GgF+9dNceMHPolDSYWa6UaDTUbHVrEI\/u92nGgE+09EM4hozGms+oDdPixBcSvttvgXRm455rJ+ZTaDcMkKz9WdmF2YDeID3TP7\/Q4SgQM+0BNhlnwaPXPAB7pnFvodJAIHfKAnwiz5NHrmgA90zyz0O0gEDvhAT4RZ8mn0zAEf6J5Z6HeQCBz4fzUaknMUBRQbAAAAAElFTkSuQmCC","height":112,"width":186}}
%---
