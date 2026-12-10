"""Summarize the original source-by-lineage atlas score footprint."""

from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parents[1]
scores = pd.read_csv(OUT / 'results/profile_scores.csv')
source = OUT.parent / 'Result4_analysis' / 'data/atlas_cell_metadata.parquet'
cellmeta = pd.read_parquet(source, columns=['species_namespace','identity_level2','source_label'])

human=cellmeta[cellmeta.species_namespace.eq('human')].copy()
mapping={'Epithelial_cell':'Epithelial','Monocyte':'Myeloid','Macrophage':'Myeloid','Dendritic_cell':'Myeloid','Neutrophil':'Myeloid','B_cell':'B','Plasma_cell':'B','T_cell':'T / NK','NK_cell':'T / NK','Fibroblast':'Stromal','Endothelial_cell':'Stromal','Smooth_muscle_cell':'Stromal','Pericyte':'Stromal','Mural_cell':'Stromal','Mesothelial_cell':'Stromal','Stromal_unresolved':'Stromal'}
human['display_lineage']=human.identity_level2.astype(str).map(mapping).fillna('Other')
footprint=human.groupby(['source_label','display_lineage'],observed=True).size().rename('cells').reset_index()
assert footprint.cells.sum()==2119831
footprint.to_csv(OUT/'results/atlas_human_lineage_footprint.csv',index=False)
localization=scores[scores.view.eq('canonical')&scores.cells.ge(30)].copy()
localization['display_lineage']=localization.analysis_celltype.map(mapping).fillna('Other')
# Equal unit within component; equal component within source. These are descriptive
# relative expression summaries across heterogeneous contexts, not infection effects.
unitmeans=localization.groupby(['source_label','study_id','analysis_unit','display_lineage'])['CRRM388'].mean()
studymeans=unitmeans.groupby(['source_label','study_id','display_lineage']).mean()
sourcemeans=studymeans.groupby(['source_label','display_lineage']).mean().rename('relative_CRRM388').reset_index()
sourcemeans.to_csv(OUT/'results/atlas_source_relative_localization.csv',index=False)
