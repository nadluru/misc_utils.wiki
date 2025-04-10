# dwi ~ loneliness
## overview of steps
```bash
{dwi.csv, loneliness.csv} ->
R[design & contrast matrices, 4dfiles] ->
bash[condor/palm] ->
bash[cluster stats] ->
R[joining] -> palm_results.csv
```
## generating design and contrast matrices, and 4d files in R
### load the libraries
```r
c('tidyverse', 'ggplot2', 'haven') |> 
  lapply(require, character.only = T)
```
```r
# read the spss file
read_sav('Y:/midus3/processed_data/loneliness_DWI/data/M3_P5_Loneliness_processed_reduced_diffusion.sav') |> # View() # view the data at each step
  mutate(across(
    # remove the mean from the appropriate columns
    # here everything else except MIDUSID
    -c(MIDUSID),
    ~ . - mean(., na.rm = T))) |> # View()
  (\(.)
   {
     pmap(
       list(
         # specify the models
         list(
           # main effect models
           '~UCLA_Lonely', # model 1
           '~UCLA_Lonely + C5PAGE', #2
           '~UCLA_Lonely + C5PAGE', #3
           '~UCLA_Lonely + C5PAGE + Sex + Race + Education', #4
           '~UCLA_Lonely + Social_Network_Index', #5
           '~UCLA_Lonely + C5PAGE + Sex + Race + Education + Social_Network_Index', #6
           
           # interaction models
           '~UCLA_Lonely * C5PAGE', #7
           '~UCLA_Lonely * C5PAGE + Sex + Race + Education', #8
           '~UCLA_Lonely * C5PAGE + Social_Network_Index', #9
           '~UCLA_Lonely * C5PAGE + Sex + Race + Education + Social_Network_Index' #10
         ),
         # specify the contrasts correspondingly
         list(
           # main effects
           # '~UCLA_Lonely'
           c(0, 1,
             0, -1), #1
           # '~UCLA_Lonely + C5PAGE'
           c(0, 1, 0,
             0, -1, 0), #2
           # '~UCLA_Lonely + C5PAGE'
           c(0, 0, 1,
             0, 0, -1), #3
           # '~UCLA_Lonely + C5PAGE + Sex + Race + Education'
           c(0, 1, 0, 0, 0, 0,
             0, -1, 0, 0, 0, 0), #4
           # '~UCLA_Lonely + Social_Network_Index'
           c(0, 1, 0,
             0, -1, 0), #5
           # '~UCLA_Lonely + C5PAGE + Sex + Race + Education + Social_Network_Index'
           c(0, 1, 0, 0, 0, 0, 0,
             0, -1, 0, 0, 0, 0, 0), #6
           
           # interaction models
           # '~UCLA_Lonely * C5PAGE'
           c(0, 0, 0, 1,
             0, 0, 0, -1), #7
           # '~UCLA_Lonely * C5PAGE + Sex + Race + Education'
           c(0, 0, 0, 0, 0, 0, 1,
             0, 0, 0, 0, 0, 0, -1), #8
           # '~UCLA_Lonely * C5PAGE + Social_Network_Index'
           c(0, 0, 0, 0, 1,
             0, 0, 0, 0, -1), #9
           # '~UCLA_Lonely * C5PAGE + Sex + Race + Education + Social_Network_Index'
           c(0, 0, 0, 0, 0, 0, 0, 1,
             0, 0, 0, 0, 0, 0, 0, -1) #10
         ),
         seq(1, 10) # indices for the models and contrasts
       ),
       function(m, c, i){
         pmap(
           list(
             # matrices
             list(
               model.matrix(as.formula(m), .),
               c |> matrix(nrow = 2,
                           byrow = T)
             ),
             # file names
             paste0('Y:/midus3/processed_data/loneliness_DWI/model_contrast_matrices/',
                    gsub('\\s*', '', substring(m, 2))) |>
               (\(.) gsub('\\*', 'X', .))() |> 
               (\(.)
                list(paste0(., '_i_', i, '_model.txt'),
                     paste0(., '_i_', i, '_contrast.txt'))
                # c |> str_c(collapse = '-'),
                # '.txt'))
               )()
           ),
           ~..1 |> 
             write.table(..2,
                         row.names = F,
                         col.names = F,
                         sep = '\t',
                         quote = F)
         )
       }
     )
     # writing the 4d files
     # dwi csv
     read.csv('Y:/midus3/processed_data/dmri_transformations/dki_tspoon.csv') |> 
       (\(.)
        list(.,
        read.csv('Y:/midus3/processed_data/dmri_transformations/dmri_updated.csv') |>
		       # excluding certain measures not relevant for these analyses
               filter(model != 'cdti',
                      !(measure %in% c('ad', 'ak', 'fe',
                                       'mtvfextra',
                                       'ias_da_perp',
                                       . |> pull(measure) |> 
                                         unique()
                      ))))
       )() |> bind_rows() |>
       # joining with the loneliness csv
       inner_join(., by = c('id' = 'MIDUSID')) |>
       group_by(model, measure) |>
       group_map(~paste0('/study/midus3/processed_data/loneliness_DWI/4dfiles/',
                         gsub(' ', '_', .y |> reduce(paste)), '_loneliness') |>
                   (\(.) paste('fslmerge -t', .))() |>
                   paste(.x |> pull(fn) |> reduce(paste))) |>
       # we can use this block when running from a place where fslmerge is available
       # walk(~system(.))
       walk(~write(.,
                   'Y:/midus3/processed_data/loneliness_DWI/4dfiles/run_me.sh',
                   append = T,
                   sep = '\n'))
  }
  )()
```  
## running palm in bash
### convert the design and contrast matrices to be compatible with palm
```bash
parallel -k '
parallel --bar --rpl '\''{p} s:.txt::'\'' -I // Text2Vest // {p}.{2} ::: /study/midus3/processed_data/loneliness_DWI/model_contrast_matrices/*_{1}.txt
' ::: model contrast :::+ mat con
```
### generating condor dag file for submitting palm jobs
```bash
# dwi models (#4) x loneliness models (#10) x masks (#3) = #120 jobs
# dwi: dti, noddi, dki, wmti
# loneliness (see the block above)
# masks: wm skeleton, amygdala, hippocampus
parallel --bar '
source condor_utilites/CondorFunctions.sh # condor_utilities folder is available on this repository.
export job={1}_{3/.}_{4/.}
export numCPUs=1
export RAM="32 Gb"
export initialDir={5}/{3/.}/condor_logs;mkdir -p $initialDir
export executable=/study/midus3/processed_data/loneliness_DWI/palm_exec/palm/palm
export args=$(echo {2} -d {3} -t {=3 s:_model.mat:_contrast.con: =} -m {4} -o {5}/{3/.}/{1}_{3/.}_{4/.} -tfce2D -n 500 -accel gamma -T -save1-p -npc -corrmod)
CondorEcho' \
::: dti noddi dki wmti \
:::+ "$(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_{fa,md,rd}_loneliness.nii | sed "s:^:-i :" | tr "\n" " ")" \
"$(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/mtnoddi*_loneliness.nii | sed "s:^:-i :" |tr "\n" " ")" \
"$(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_qc_{mk,rk}_loneliness.nii | sed "s:^:-i :" | tr "\n" " ")" \
"$(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_qc_{awf,eas*,ias*}_loneliness.nii | sed "s:^:-i :" | tr "\n" " ")" \
::: /study/midus3/processed_data/loneliness_DWI/model_contrast_matrices/*_model.mat \
::: /study/midus3/processed_data/loneliness_DWI/template/m3/{average_fa_1mm_skeleton,hippo_mask_study,Amygdala_mask_study}.nii \
::: /study/midus3/processed_data/loneliness_DWI/palm \
> /study/midus3/processed_data/loneliness_DWI/loneliness_DWI_05162024.dag

condor_submit_dag /study/midus3/processed_data/loneliness_DWI/loneliness_DWI_05162024.dag
```
## generating cluster statistics in bash
### overview of next steps
tbss_fill with threshold -> connectedcomp -> {
. -> cluster stats, 
. -> mni -> atlasquery, 
. -> ortho views
}
### tbss_fill the full set of 1-p value files
```bash
# {tfce, vox} x {npc, tstat} x {fwep, mfwep, uncp} = 12 combinations
parallel --bar '
mkdir -p {1//}/visualization
tbss_fill {1} 0.95 {2} {1//}/visualization/{1/.}_fill' ::: /study/midus3/processed_data/loneliness_DWI/palm/*/*{fwep,uncp}*.nii ::: /study/midus3/processed_data/dmri_transformations/sharp_averages/average_fa.nii.gz
```
### connectedcomp
```bash
parallel --dry-run --plus '
fslmaths {} -bin {..}_bin
connectedcomp {..}_bin {..}_bin_cc' ::: /study/midus3/processed_data/loneliness_DWI/palm/*/visualization/*fill.nii.gz
```
### cluster sizes
```bash
parallel --bar -k --plus \
--rpl '{tokens} 
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(m[0-9]+)_.*(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,\8,\9:;
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,,\8:' '
fslstats -K {} {} -V -C | awk '\''{print $1}'\'' | \
parallel -j1 -k -I // --progress --seqreplace "/#/" "
num_clusters=$(fslstats {} -R | awk '\''{printf "%d", $2}'\'')
echo C\$(((/#/-1)%\$num_clusters+1)),//,{tokens}"' \
::: /study/midus3/processed_data/loneliness_DWI/palm/*/visualization/*cc.nii.gz | \
sed "1s:^:cluster,clustersize,dwi,loneliness,index,source_mask,cluster_approach,stat,ptype,dwi_m,contrast\n:" > /study/midus3/processed_data/loneliness_DWI/palm/clustersize_comprehensive.csv
```
### dwi in clusters in population template space
```bash
parallel -j24 --bar '
ls /study/midus3/processed_data/loneliness_DWI/palm/{5/.}/visualization/{1}*tstat*_{2}_*cc.nii.gz ls /study/midus3/processed_data/loneliness_DWI/palm/{5/.}/visualization/{1}*npc_fisher*cc.nii.gz | \
parallel -j1 -I %% -k --plus --progress \
--rpl '\''{tokens} 
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(m[0-9]+)_.*(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,\8,\9:;
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,,\8:'\'' '\'' 
fslstats -t -K %% {4} -P 50 | \
parallel -j1 -k -I // --progress --slotreplace "/%/" --seqreplace "/#/" " num_clusters=$(fslstats %% -R | cut -d" " -f2 | sed "s:\.0.*::")
echo S\$(((/#/-1)/\$num_clusters+1)),C\$(((/#/-1)%\$num_clusters+1)),//,{3},{tokens}" '\'' ' \
::: dti dti dti noddi noddi noddi dki dki wmti wmti wmti wmti \
:::+ m1 m2 m3 m1 m2 m3 m1 m2 m1 m2 m3 m4 \
:::+ fa md rd csf ndi odi mk rk awf eas_de_perp eas_tort ias_da \
:::+ $(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_{fa,md,rd}_loneliness.nii) $(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/mtnoddi*_loneliness.nii) $(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_qc_{mk,rk}_loneliness.nii) $(ls /study/midus3/processed_data/loneliness_DWI/4dfiles/dki_qc_{awf,eas*,ias*}_loneliness.nii) \
::: /study/midus3/processed_data/loneliness_DWI/model_contrast_matrices/*_model.mat | \
sed 's:" "::g;1s:^:id,cluster,median,dwi_m_name,dwi,loneliness,index,source_mask,cluster_approach,stat,ptype,dwi_m,contrast\n:' > /study/midus3/processed_data/loneliness_DWI/palm/cluster_dwi_comprehensive.csv
```
### save individual cluster images (C[0-9]+) from the connected component (cc) images
```bash
parallel --bar --plus 'seq -f "%02g" 1 $(fslstats {1} -R | awk '\''{print int($2)}'\'') | \
parallel -I // --bar "
fslmaths {1} -thr // -uthr // {1..}_C//"' \
::: /study/midus3/processed_data/loneliness_DWI/palm/*/visualization/*cc.nii.gz
```
### warping cc_C[0-9]+ to mni with integer valued interpolation
```bash
find /study/midus3/processed_data/loneliness_DWI/palm/ -regex '.*/visualization/.*_cc_C[0-9]+\.nii\.gz' | \
parallel --progress --plus '
mkdir -p {//}/cc_C_mni_int
antsApplyTransforms -d 3 \
-i {} \
-r $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
-t [/study/midus3/processed_data/loneliness_DWI/template/transforms/m3/MNI_to_study0GenericAffine.mat,1] \
-t /study/midus3/processed_data/loneliness_DWI/template/transforms/m3/MNI_to_study1InverseWarp.nii.gz \
-n genericlabel \
-o {//}/cc_C_mni_int/{/..}_in_mni_int.nii.gz \
-v'
```
### warping cc files to mni with linear interpolation for fsleyes
```bash
parallel --bar --plus '
mkdir -p {//}/cc_mni
antsApplyTransforms -d 3 \
-i {} \
-r $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
-t [/study/midus3/processed_data/loneliness_DWI/template/transforms/m3/MNI_to_study0GenericAffine.mat,1] \
-t /study/midus3/processed_data/loneliness_DWI/template/transforms/m3/MNI_to_study1InverseWarp.nii.gz \
-n linear \
-o {//}/cc_mni/{/..}_in_mni.nii.gz \
-v' \
::: /study/midus3/processed_data/loneliness_DWI/palm/*/visualization/*cc.nii.gz
```
### atlasquery of cc_C[0-9]+_in_mni_int files
```bash
# dwi x loneliness -> clusters -> . x atlasquery
find /study/midus3/processed_data/loneliness_DWI/palm/ -regex '.*/visualization/cc_C_mni_int/.*_cc_C[0-9]+_in_mni_int\.nii\.gz' | \
parallel -k --plus --progress \
--rpl '{tokens} 
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(m[0-9]+)_.*(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,\8,\9:;
s:.*/(dti|dki|noddi|wmti)_(.*)_(i_[0-9]+)_model_(.*)_(vox|tfce).*_(tstat|npc_fisher).*_(fwep|mfwep|uncp).*_(c[0-9]+)_(.*):\1,\2,\3,\4,\5,\6,\7,,\8:' \
--rpl '{r} s: :-:g' '
atlasquery -a {2} -m {1} | \
sed -E '\''s:,:-:g;s/(.*)(:)([0-9].*)/\1,\3/g;s:^:{1tokens},{=1 s:.*cc_(.*)_in_mni.*:\1: =},{2r},:g'\''
' \
:::: - \
:::: <(atlasquery --dumpatlases | grep -iv Macaque) | \
sed '1s:^:dwi,loneliness,index,source_mask,cluster_approach,stat,ptype,dwi_m,contrast,cluster,atlasname,regionname,probability\n:;s:tbss_harmonized_::g' > /study/midus3/processed_data/loneliness_DWI/palm/cluster_fslatlases_comprehensive.csv
```
### fsleyes rendering
```bash
# might need to run on a system without needing x-forwarding
find /study/midus3/processed_data/loneliness_DWI/palm/ -regex '.*/visualization/cc_C_mni/.*_cc_C[0-9]+_in_mni\.nii\.gz \| .*/visualization/cc_mni/.*cc_in_mni\.nii\.gz' | \
parallel -k -j1 --plus --dry-run --rpl '{o} s:(.*visualization/).*:\1fsleyes:' '
mkdir -p {o}
visualize_tbss_clusters.sh {} {o}'
```
### organizing the fsleyes rendered images
```bash
# organizing the pdfs by loneliness model, mask, cluster approach, stat, and p-type
mkdir -p /study/midus3/processed_data/loneliness_DWI/palm/clusters_comprehensive_pdfs_organized
parallel --bar -j24 'pdfunite $(ls {2//}/clusters_comprehensive_{cc_,}pdfs/{1}*{2/}*{3}*{4}*{5}*{6}*.pdf 2>/dev/null) {2//}/clusters_comprehensive_pdfs_organized/{1}_{2/}_{3}_{4}_{5}_{6}_clusters.pdf 2>/dev/null' ::: dti dki noddi wmti ::: /study/midus3/processed_data/loneliness_DWI/palm/*_model ::: average_fa_1mm_skeleton hippo_mask_study Amygdala_mask_study ::: tfce vox ::: npc tstat ::: uncp fwep mfwep
```
## saving palm results csv in R
```r
# data frame for cross-product with measures for npc_fisher based clusters
list(data.frame(dwi = c(rep('dti', 3), 
                        rep('dki', 2), 
                        rep('noddi', 3), 
                        rep('wmti', 4))) |> 
       group_by(dwi) |> 
       mutate(dwi_m = paste0('m', row_number()), 
              stat = 'npc_fisher')) |>
  map2('Y:/midus3/processed_data/loneliness_DWI/', ~ 
         ..2 |> # ..2 refers to the second argument passed to map2 which is the path above
         (\(.) # ..2 is from now on referred to using . for simplicity of presentation
                 # reading the dwi in clusters
                 read.csv(paste0(., 
                                 'cluster_dwi_comprehensive.csv'), 
                          na.strings = c('')) |> 
                   # inputting m1, m2, m3, m4 for npc_fisher rows
                   mutate(dwi_m = 
                            case_when(
                              str_detect(dwi_m_name, 'fa|csf|mk|awf') ~ 'm1',
                              str_detect(dwi_m_name, 'md|ndi|rk|eas_de_perp') ~ 'm2',
                              str_detect(dwi_m_name, 'rd|odi|eas_tort') ~ 'm3',
                              str_detect(dwi_m_name, 'ias_da') ~ 'm4')) |>
                   left_join(
                     # reading the cluster size info
                     read.csv(paste0(., 'clustersize_comprehensive.csv'), 
                              na.strings = c('')) |> 
                       (\(.)
                        ..1 |> # ..1 is the data frame created at the beginning the monad
                          right_join(
                            . |> 
                              filter(stat == 'npc_fisher') |> 
                              select(-dwi_m)) |>
                          bind_rows(. |> 
                                      filter(stat != 'npc_fisher'))
                        )()
                     ) |> 
                   left_join(
                     # reading the atlas query info
                     read.csv(paste0(., 'cluster_fslatlases_comprehensive.csv')) |> 
                       (\(.)
                        ..1 |> # ..1 is the data frame created at the beginning the monad
                          right_join(
                            . |> 
                              filter(stat == 'npc_fisher') |> 
                              select(-dwi_m)) |>
                          bind_rows(. |> filter(stat != 'npc_fisher'))
                        )() |> 
                       group_by(across(-c(regionname, probability))) |> 
                       arrange(probability |> desc()) |> 
                       filter(row_number() == 1)) |> 
                   # joining with the loneliness csv
                   left_join(
                     read_sav(paste0(., 
                                     'M3_P5_Loneliness_processed_reduced_diffusion.sav')) |> 
                       mutate(across(
                         # remove the mean from the appropriate columns
                         # here everything else except MIDUSID
                         -c(MIDUSID),
                         ~ . - mean(., na.rm = T))) |> 
                       mutate(id = paste0('S', 1:n()))
                     ) |> 
                   (\(.)
                    {
                      # writing the output without npc_fisher stats
                      . |> 
                        filter(stat != 'npc_fisher') |> 
                        write.csv(paste0(., 
                                         'palm_results_comprehensive_sans_npc_fisher.csv'), 
                                  row.names = F, 
                                  quote = F)
                      # writing the output with npc_fisher stats
                      . |> 
                        filter(stat == 'npc_fisher') |> 
                        write.csv(paste0(., 
                                         'palm_results_comprehensive_npc_fisher.csv'), 
                                  row.names = F, 
                                  quote = F)
                      }
                    )()
                 )()
  )
```
# output file naming
- The clusters are in MNI space at 1 mm$^3$ isotropic voxel resolution.
  - For the in-house example the exact location is /study/midus3/processed_data/dmri_transformations/palm_dwi_affect/visualization/stat_in_mni_maps
- The clusters are selected to have at least 500 voxels for whole brain masks. No voxel count filter for amygdala and hippo masks.
- The output PDF files are organized in subfolders named exactly as the `dwi ~ affect` models. Within each of those model folders there are corrected `fwep` and uncorrected `uncp` subfolders.
- The PDF files show sagittal, coronal, axial views of the significant clusters in the bounding box spanning the full set of significant clusters.
- The title also includes the model and statistical information and the number of voxels in the cluster/number of slices.
-The PDF files themselves are named as follows.

- `dwi-model_affect_model-index_source-mask_cluster-approach_stat-type_pvalue-type_dwi-measure-index_contrast_thr_in_mni_dwi-measurename(s)_fill.pdf`
   - `dwi-model` $\in$ `{dti, dki, noddi, wmti}`
   - `affect_model-index` is the independent affect variable and the model index
   - `source-mask` $\in$ `{white matter skeleton, amygdala, hippocampus}`
   - `cluster-approach` $\in$ `{tfce, vox}`
   - `stat-type` $\in$ `{tstat, npc_fisher}`
   - `pvalue-type` $\in$ `{fwep, mfwep, uncp}`
       - `mfwep` files show results that are modality specific but family-wise error corrected across measures
       - contrast this with `npc_fisher` and `fwep` which show results that are across measures and family-wise error corrected across modalities
   - `dwi-measure-index` $\in$ `{m1, m2, m3, etc.}`
   - `contrast` $\in$ `{c1, c2}`
   - `dwi-measurename(s)` $\in$ `{fa,md,mk,rk,ndi,odi, etc.}`

## conjunction visualization
- In addition to visualizing results across measures within each diffusion model we can perform a conjunction visualization of the results across the diffusion models for each of the affect model of interest.
- Exact location for the in-house analysis /study/midus3/processed_data/dmri_transformations/palm_dwi_affect/visualization/conjunction_in_mni
- Naming conventions
  - affect-{wm, gm}--affect_model--source-mask--cluster-approach--stat-type--pvalue-type--contrast_fill_conjunction.pdf
### combined plots for conjunction based results
- base path /study/midus3/processed_data/dmri_transformations/palm_dwi_affect/visualization/stat_plots/conjunction/take2/combined_plots
- Each of the subfolders in the (loneliness_wm, loneliness_gm, purpose_gm) is named based on the dwi ~ affect model.
- The plots for different clusters are combined into single PDFs for each of the uncorrected pvalues (uncp), family wise error corrected pvalues (fwep), and the multivariate family wise error corrected pvalues (mfwep).
- The plot filenames and the plots themselves are annotated with the following
  - affect model
  - source mask (white/gray matter skeleton, amygdala, hippocampus)
  - cluster correction approach (tfce or vox)
  - statistic type (npc_fisher or tstat)
  - pvalue type (uncp, fwep, mfwep)
  - dwi measure (measures from either dti, noddi, dki, wmti)
  - cluster mask type (bin - binarized mask or bin_cc - connected components of the binarized mask)
  - cluster label
  - number of voxels in the cluster