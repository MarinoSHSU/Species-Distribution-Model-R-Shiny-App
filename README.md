App Descriptions

1-Species_Occurrence_Data_Filter: User can either input csv file from gbif or input genus and species name to download directly from gbif and idigbio.
Users can then stratify and filter data based on country.
Input: (optional) raw.csv
Outputs: clean.csv

2-Pseudoabsence : Generates Test/training data. As well as pseudoabsence data.
Input: clean.csv
Output: test.csv, train.csv, absence.csv

3-ENVPRED: Downloads and compiles Enviromental Predictors into a single raster fitted to occurance data.
Input: clean.csv
Output: predictors.tif

4-Collinearity: Removes envrionmental predictors from raster that predict each other.
Input: predictors.tif, clean.csv
Output: predictors.tif

5,6,7- BRT, GAM, Maxent: Create models, see predictions.
Input: train.csv, absence.csv, predictors.tif
Outputs: BRT.mod, BRT.tif / GAM.mod, GAM.tif / ME.mod, ME.tif

8- Ensemble&Evaluation: Combines BRT, GAM and ME models into a ensemble model. And evaluates each model by a varity of statistics.
Input: test.csv, absence.csv, BRT.tif, GAM.tif, ME.tif
Outputs: ENS.tif, EVALS.csv

Apps will check/download rasters, plots, graphs, csv's into working directory.
