This repository contains the data and code necessary to reproduce the results of the paper by Giliberti et al., "Host phenotype classification from human microbiome data is mainly driven by the presence of microbial taxa", under review. You can find here a **Tutorial** aiming at replicate the entire analysis pipeline on a single example dataset (Castro-NallarE_2015); the entire code necessary to replicate paper results and figures/tables can be found under the section **"Replicate paper results"**.

Please note we tested the code using Python 3.7 and these package versions:
```
backcall==0.2.0
cycler==0.10.0
decorator==4.4.2
ipython==7.18.1
ipython_genutils==0.2.0
jedi==0.18.1
joblib==0.17.0
kiwisolver==1.2.0
matplotlib==3.2.2
numpy==1.15.4
pandas==1.1.3
parso==0.8.0
patsy==0.5.1
pexpect==4.8.0
pickleshare==0.7.5
pip==22.0.3
prompt-toolkit==3.0.8
ptyprocess==0.6.0
Pygments==2.7.1
pyparsing==2.4.7
python-dateutil==2.8.1
pytz==2020.1
scikit-learn==0.23.2
scipy==1.5.2
setuptools==60.9.3
six==1.15.0
statsmodels==0.11.1
threadpoolctl==2.1.0
tornado==6.0.4
traitlets==5.0.5
wcwidth==0.2.5
wheel==0.37.1
```

# Tutorial
We show the entire analysis pipeline necessary to analyze the dataset "Castro-NallarE_2015" with the aim of building classifcaiton models and identify biomarkers from taxonomic profiles in a small case-control study composed by patients affected by schizophrenia (N = 16) and healthy controls (N = 16).

Before running the analyses, you just need to save the [relative abundance input file](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/blob/main/tutorial_github/data/shotgun/profiles_metadata_table.txt) and the python scripts (*.py) available in the folder [code/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/code) into a single folder.

## Selecting a subset of samples (using dataset_selection.py)
```
python dataset_selection.py -h
usage: dataset_selection.py [-h] [-z FEATURE_IDENTIFIER] [-s SELECT]  
                            [-r REMOVE] [-i INCLUDE] [-e EXCLUDE] [-t]  
                            [INPUT_FILE] [OUTPUT_FILE]  

positional arguments:  
  INPUT_FILE            The input dataset file [stdin if not present]  
  OUTPUT_FILE           The output dataset file  

optional arguments:  
  -h, --help            show this help message and exit  
  -z FEATURE_IDENTIFIER, --feature_identifier FEATURE_IDENTIFIER
                        The feature identifier
  -s SELECT, --select SELECT
                        The samples to select
  -r REMOVE, --remove REMOVE
                        The samples to remove
  -i INCLUDE, --include INCLUDE
                        The fields to include
  -e EXCLUDE, --exclude EXCLUDE
                        The fields to exclude
  -thr THRESHOLD {0,0.1,0.01,0.001,0.0001}, --threshold THRESHOLD {0,0.1,0.01,0.001,0.0001}
                        the threshold level to generate the boolean matrix
  -t, --tout            Transpose output dataset file
```
1. From the input file that contains the taxononomic profiles from several datasets, we select only the 32 samples associated with the dataset Castro-NallarE_2015. Here we keep the original relative abundance values:
```
python dataset_selection.py profiles_metadata_table.txt Castro-NallarE_2015_abundance.txt -z k__A:k__B -s dataset_name:Castro-NallarE_2015,study_condition:control:schizophrenia -i feature_level:s__,dataset_name:study_condition -e feature_level:t__
```
* Input file: The input matrix (metadata/features on the rows with the first column that denotes the metadata/feature identifier; samples on the columns) with the species-level relative abundances;
* Output file: The output matrix with selected samples and selected features/metadata as defined in the command line;
* Feature identifier: The pattern that identifies features, the rest is considered as metadata. Setting it to "k__A:k__B" implies definining all bacterial and archaeal values as features;
* Selection of samples: The pair of options "-s" (SELECT) and "-r" (REMOVE) defines which are the samples to select and remove. In this example, we select samples having "Castro-NallarE_2015" in the field "dataset_name" and having "control" OR "schizophrenia" in the field  "study_condition";
* Selection of metadata/features: The pair of options "-i" (INCLUDE) and "-e" (EXCLUDE) defines which are the metadata/features to include and exclude. In this example, we select features that go from species (included, denoted as "s__") to sub-species (excluded, denoted as "t__") levels. Moreover, we keep only the metadata fields "dataset_name" AND "study_condition";
* Threshold level: If not specified, the original values in terms of relative abundances are kept. Otherwise, the values are converted in a binary format (values <= the threshold value are forced to 0, the rest to 1).

2. We can generate as output file a binary representation by simplying changing the parameter "-thr". Here, relative abundance values < 0.0001% are forced to 0, the rest to 1:  
```
python dataset_selection.py profiles_metadata_table.txt Castro-NallarE_2015_boolean.txt -z k__A:k__B -s dataset_name:Castro-NallarE_2015,study_condition:control:schizophrenia -i feature_level:s__,dataset_name:study_condition -e feature_level:t__ -thr 0.0001
```

3. We can also select taxonomic profiles at a different taxonomic level. Here, we move from species to genus level representation:
```
python dataset_selection.py profiles_metadata_table.txt Castro-NallarE_2015_genus_boolean.txt -z k__A:k__B -s dataset_name:Castro-NallarE_2015,study_condition:control:schizophrenia -i feature_level:g__,dataset_name:study_condition -e feature_level:s__ -thr 0.0001
```  

## Running a prediction analysis (using classification.py)  
```
python classification.py -h
usage: classification.py [-h] [-z FEATURE_IDENTIFIER] [-d DEFINE] [-t TARGET]
                          [-u UNIQUE] [-b] [-r RUNS_N] [-p RUNS_CV_FOLDS] [-w]
                          [-l {rf,lsvm,svm,lasso,enet}] [-i {lasso,enet}]
                          [-f CV_FOLDS] [-g CV_GRID] [-s CV_SCORING]
                          [-j FS_GRID] [-re {rf,svm}] [-c {gini,entropy}]
                          [-mf {0.001,0.01,0.1,0.2,0.3,0.5,0.4,0.6,1.0,100,auto,sqrt,0.33,None,log2}]
                          [-nt NUMBER_OF_TREES] [-nsl NUMBER_SAMPLE_PER_LEAF]
                          [-oob] [-df] [-cc CHOOSE_CUT]
                          [-wc WEIGHT_CLASSES WEIGHT_CLASSES] [-hv {0,1,2}]
                          [-e FIGURE_EXTENSION] [-nc NCORES] [-lk] [--no_norm]
                          [-ovec OBJECTIVE_VECTOR]
                          [INPUT_FILE] [OUTPUT_FILE]

MetAML - Metagenomic prediction Analysis based on Machine Learning

positional arguments:
  INPUT_FILE            the input dataset file [stdin if not present]
  OUTPUT_FILE           the output file [stdout if not present]

optional arguments:
  -h, --help            show this help message and exit
  -z FEATURE_IDENTIFIER, --feature_identifier FEATURE_IDENTIFIER
                        the feature identifier
  -d DEFINE, --define DEFINE
                        define the classification problem
  -t TARGET, --target TARGET
                        define the target domain
  -u UNIQUE, --unique UNIQUE
                        the unique samples to select
  -b, --label_shuffling
                        label shuffling
  -r RUNS_N, --runs_n RUNS_N
                        the number of runs
  -p RUNS_CV_FOLDS, --runs_cv_folds RUNS_CV_FOLDS
                        the number of cross-validation folds per run
  -w, --set_seed        setting seed
  -l {rf,lsvm,svm,lasso,enet}, --learner_type {rf,lsvm,svm,lasso,enet}
                        the type of learner/classifier
  -i {lasso,enet}, --feature_selection {lasso,enet}
                        the type of feature selection
  -f CV_FOLDS, --cv_folds CV_FOLDS
                        the number of cross-validation folds for model
                        selection
  -g CV_GRID, --cv_grid CV_GRID
                        the parameter grid for model selection
  -s CV_SCORING, --cv_scoring CV_SCORING
                        the scoring function for model selection
  -j FS_GRID, --fs_grid FS_GRID
                        the parameter grid for feature selection
  -re {rf,svm}, --refine {rf,svm}
                        after selecting features with random forest, you can
                        try also svm on reduced sets (not implemented)
  -c {gini,entropy}, --rf_criterion {gini,entropy}
                        Impurity criterion (random forest)
  -mf {0.001,0.01,0.1,0.2,0.3,0.5,0.4,0.6,1.0,100,auto,sqrt,0.33,None,log2}, --rf_max_features {0.001,0.01,0.1,0.2,0.3,0.5,0.4,0.6,1.0,100,auto,sqrt,0.33,None,log2}
                        Feature sample/percentage (random forest)
  -nt NUMBER_OF_TREES, --number_of_trees NUMBER_OF_TREES
                        # of estimator trees (random forest)
  -nsl NUMBER_SAMPLE_PER_LEAF, --number_sample_per_leaf NUMBER_SAMPLE_PER_LEAF
                        minimum # sample per leaf (random forest)
  -oob, --oob_score     Enable out-of-bag choice in random forest
  -df, --disable_features
                        Doesn't perform the features selectionwhich follows
                        std random forest (random forest)
  -cc CHOOSE_CUT, --choose_cut CHOOSE_CUT
                        comma-separated list of numbers which will substitute
                        the std features cuts (10,20,...,150)
  -wc WEIGHT_CLASSES WEIGHT_CLASSES, --weight_classes WEIGHT_CLASSES WEIGHT_CLASSES
  -hv {0,1,2}, --how_verbose {0,1,2}
  -e FIGURE_EXTENSION, --figure_extension FIGURE_EXTENSION
                        the extension of output figure
  -nc NCORES, --ncores NCORES
                        -1 set to all the available cores.
  -lk, --linear_kernel
  --no_norm             Disable per-sample normalisation
  -ovec OBJECTIVE_VECTOR, --objective_vector OBJECTIVE_VECTOR
                        Like a DEFINED, but it only replaces the final vector
                        on which to predict on
```
1. We can easily run a cross-validation analysis aiming at discriminating schizophrenia patients from healthy subjects, using random forests as classifier:
```
python classification.py Castro-NallarE_2015_abundance.txt Castro-NallarE_2015_rf -d 1:study_condition:schizophrenia -w -l rf -g [] -nt 500 -nsl 5 -c entropy -nc 10
```
* Input file: The data matrix with taxonomic profiles generated in the previous paragraph;
* Output file: The classification results are saved in multiple files with prefix "Castro-NallarE_2015_rf": *.txt (main output with prediction accuracies and feature importance scores), *_estimations.txt (estimation values), *_roccurve.txt (ROC curve values), *_pca.png (PCA plot; file extension can be changed through -e):
* Definition of the classification problem: In this example, samples having "schizophrenia" in the metadata field "study_condition" are assigned to class/label 1 (the rest is set automatically to 0);
* By specifying "-w" (seed setting) guarantees that different script executions (also changing parameters such as the classifier type) are characterized by the same training and validation splits in the cross-validation procedure. This is crucial for doing statistical tests across different executions (e.g., by changing the classifier type);
* Definition of the learner/classifier: Different learner/classifier types are implemented (default = "rf", i.e., random forests);
* Definition of model selection and feature selection parameters: Default parameters can be changed by changing the parameter "-g". In this example, by setting "-g []" in combination with rf as classifier disables the re-training of the model on the most discriminative features (this can save a lot of time, although only results on the entire feature set are saved);
* Other parameters specific to the classifier type can be specified. In this example, we set the number of trees, the number of samples per leaf, and the impurity criterion for random forests. We keep the default values for all the other parameters;
* Definition of the number of cores ("-nc"): All available cores can be used by setting it to -1.

2. Results using other classifiers can be obtained by simply changing the parameter "-l": "rf" (random forests; default), "svm" (support vector machines with RBF kernel), "lsvm" (linear support vector machines), "lasso" (least absolute shrinkage and selection operator), "enet" (elastic net). Here we want to use lasso:
```
python classification.py Castro-NallarE_2015_abundance.txt Castro-NallarE_2015_lasso -d 1:study_condition:schizophrenia -w -l lasso
```

## Extracting metrics from output results
1. Running classification.py generates multiple output files. Classification accuracies are saved in terms of five metrics (i.e., AUC, AUPRC, precision, recall, F1). In this example, we extract them with a simple bash script: 

```
echo -n -e Castro-NallarE_2015 '\t' > metrics.txt; grep auc Castro-NallarE_2015_rf.txt | head -n 1 >> metrics.txt
echo -n -e Castro-NallarE_2015 '\t' >> metrics.txt; grep auprc Castro-NallarE_2015_rf.txt | head -n 1 >> metrics.txt
echo -n -e Castro-NallarE_2015 '\t' >> metrics.txt; grep precision Castro-NallarE_2015_rf.txt | head -n 1 >> metrics.txt
echo -n -e Castro-NallarE_2015 '\t' >> metrics.txt; grep recall Castro-NallarE_2015_rf.txt | head -n 1 >> metrics.txt
echo -n -e Castro-NallarE_2015 '\t' >> metrics.txt; grep f1 Castro-NallarE_2015_rf.txt | head -n 1 >> metrics.txt
```

## Testing statistical differences between different models (using compute_test.py)

```
compute_test.py -h
usage: compute_test.py [-h] [-p RUNS_CV_FOLDS]
                       [INPUT_FILE] [INPUT_FILE2] [OUTPUT_FILE]

Compute if there are any statisticall significant differences between two classification models

positional arguments:
  INPUT_FILE            the input file
  INPUT_FILE2           the input file2
  OUTPUT_FILE           the output file [stdout if not present]

optional arguments:
  -h, --help            show this help message and exit
  -p RUNS_CV_FOLDS, --runs_cv_folds RUNS_CV_FOLDS
                        the number of cross-validation folds per run
```
* Input file: The file containing the predictions associated with the first classification model;
* Input file2: A second file containing the predictions associated with the second classification model;
* Output file: It contains the output of the statistical test between the two classification models;
* Number of cross-validation folds per run: It needs to be set according to the number of cross-validation folds used when running classification.py.

1. We can evaluate if there are any statistically significant differences between classification models (built using the script classification.py) using the script "compute_test.py". In this example, we compare the two classification models obtained by random forest and lasso, respectively:
```
python compute_test.py Castro-NallarE_2015_rf_estimations.txt Castro-NallarE_2015_lasso_estimations.txt Castro-NallarE_2015_test
```

## Identifying biomarkers through statistical testing (using species_test.py)
```
species_test.py -h 
usage: species_test.py [-h] -d  -o  -c1  -lvl  [-c2] -t

Perform statistical test to find which microbial species are biomarkers

optional arguments:
  -h, --help           show this help message and exit
  -d , --data          the dataset on which perform the test
  -o , --output        the output file with p-values
  -c1 , --condition1   the first condition to test
  -c2 , --condition2   the second condition to test
  -t , --task          the classification task to test
  -lvl , --level       {abundance,bool0,bool01,bool001,bool0001,bool00001} the type of data to test (relative abundance or boolean)
```
* Input dataset: The data matrix with taxonomic profiles. It can be the same given as input to classification.py;
* Outpue file: The filename where the output is saved. It is reported only the list of significant taxa with the associated p-value;
* Definition of groups for testing: Samples having value equal to "-c1" in the metadata field "-task" are assigned to class 1; similarly "-c2" defines samples belonging to class 2;
* Definition of the statistical test: If equal to "abundance" it assumes that input is represented by relative abundance values and Mann Whitney U test is applied. Otherwise, it applies a Fisher exact test by assuming a presence/absence input file.

1. In this example, we compute the statistical test on the relative abundance values:

```
python species_test.py -d Castro-NallarE_2015_abundance.txt -o Castro-NallarE_2015_abundance_markers.csv -c1 schizophrenia -lvl abundance -c2 control -t study_condition
```

# Replicate paper results
We provide the data and code (python and bash scripts) able to reproduce the results/figures/tables of the paper. Before starting, let's have an overview of the datasets used in the analysis.

## Introduction to the datasets

Main analysis is conducted on **shotgun data**, and more specifically on a set of 4,891 microbiome samples coming from 26 publicly available datasets. Besides the HMP_2012 dataset aiming at discriminating among different biological niches (i.e., body sites), the other 25 datasets are representative of case-control studies from human microbiomes (mainly from the gut):

Dataset name | Body site | # controls | Cases | # cases |
-------------|-----------|------------|-------|---------|
JieZ_2017 | Gut | 171 | ACVD | 214 | 
ChngKR_2016 | Skin | 40 | AD | 38 | 
YeZ_2018 | Gut | 45 | BD | 20 | 
RaymondF_2016 | Gut | 36 | Cephalosporins | 36
QinN_2014 | Gut | 114 | Cirrhosis | 123
FengQ_2015 | Gut | 61 | CRC | 46 | 
GuptaA_2019 | Gut | 30 | CRC | 28 | 
HanniganGD_2017 | Gut | 28 | CRC | 27
ThomasAM_2018a | Gut | 24 | CRC | 29 | 
ThomasAM_2018b | Gut | 28 | CRC | 32 | 
VogtmannE_2016 | Gut | 52 | CRC	| 52 | 
WirbelJ_2018 | Gut | 65 | CRC | 60 | 
YachidaS_2019 | Gut | 251 | CRC | 258 | 
YuJ_2015 | Gut | 53 | CRC | 75 | 
ZellerG_2014 | Gut | 54 | CRC | 61 | 
LiJ_2017 | Gut | 41 | Hypertension | 99 | 
IjazUZ_2017 | Gut | 38 | IBD | 56 | 
NielsenHB_2014 | Gut | 248 | IBD | 148 | 
GhensiP_2019_m | Oral | 49 | Mucositis | 20 | 
GhensiP_2019 | Oral | 49 | Peri-implantitis | 23 | 
Castro-NallarE_2015 | Oral | 16 | Schizophrenia | 16 | 
Heitz-BuschartA_2016 | Gut | 26 | T1D | 27 | 
KosticAD_2015 | Gut | 89 | T1D | 31 | 
KarlssonFH_2013 | Gut | 43 | T2D | 53 | 
QinJ_2012 | Gut | 174 | T2D | 170 | 

We extended the analysis to **16s rRNA data**, also in this case to multiple case-control studies:

Dataset name | Body_site | # controls | # cases | Cases |
-------------|-----------|------------|---------|-------|
Singh_2015 (EDD) | Gut | 82 | 222 | EDD |
Schubert_2014 (CDI) | Gut | 154 | 93 | CDI |
Schubert_2014 (non-CDI) | Gut | 154 | 89 | nonCDI |
Vincent_2013 (CDI) | Gut | 25 | 25 | CDI |
Youngster_2014 (CDI) | Gut | 18 | 27 | CDI |
Goodrich_2014 (OB) | Gut | 451 | 193 | OB |
Turnbaugh_2009 (OB) | Gut | 61 | 195 | OB |
Zupancic_2012 (OB) | Gut | 125 | 126 | OB |
Ross_2015 (OB) | Gut | 26 | 37 | OB |
Zhu_2013 (OB) | Gut | 16 | 25 | nonNASH-OB |
Baxter_2016 (CRC) | Gut | 172 | 120 | CRC |
Zeller_2014 (CRC) | Gut | 75 | 41 | CRC |
Wang_2012 (CRC) | Gut | 22 | 32 | NASH |
Chen_2012 (CRC) | Gut | 22 | 21 | CRC |
Gevers_2014 (IBD) | Gut | 16 | 146 | CD |
Morgan_2012 (IBD) | Gut | 27 | 72 | UC |
Papa_2012 (IBD) | Gut | 24 | 43 | UC |
Willing_2010 (IBD) | Gut | 46 | 16 | UC |
Noguera-Julian_2016 (HIV) | Gut | 57 | 292 | HIV |
Dinh_2015 (HIV) | Gut | 15 | 21 | HIV |
Lozupone_2013 (HIV) | Gut | 21 | 30 | HIV |
Son_2015 (ASD) | Gut | 44 | 59 | ASD |
Kang_2013 (ASD) | Gut | 20 | 19 | ASD |
Alkanani_2015 (T1D) | Gut | 55 | 57 | T1D |
Mejia-Leon_2014 (T1D) | Gut | 8 | 21 | T1D |
Zhu_2013 (NASH) | Gut | 16 | 22 | NASH |
Scher_2013 (ART) | Gut | 28 | 16 | PSA |
Zhang_2013 (LIV) | Gut | 25 | 25 | CIRR |
Scheperjans_2015 (PAR) | Gut | 74 | 74 | PAR |
Wong_2013 (NASH) | Gut | 22 | 32 | NASH |

## Warm-up (folders.sh)
1. You can retrieve all data and code by simply downloading the folder [tutorial_github/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github). It is organized in four main subfolders:
* [data/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/data): the data in terms of taxonomic profiles necessary to run the code;
* [code/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/code): the python scripts and bash command lines necessary to reproduce the results/figures/tables of the paper;
* [results/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/results): an intermediate and final "repository" to store the output files generated by running the code;  
* [metrics/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/metrics): a more compact representation of the "results/" folder by keeping only the classification metrics of interest (i.e., auc, auprc, f1, precision, recall).

2. **After downloading the folder "tutorial_github", please enter with the terminal into the folder [code/](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/tree/main/tutorial_github/code). All the code needs to be launched from this folder, otherwise you will get error messages and generation of any results.**

3. Before starting with the real analysis, it is required to run "folders.sh" to build the repository structure through the creation of folders and subfolders.

4. At this point, all paper results can be generated by running five bash scripts (i.e., dataset_selection.sh, biomarkers.sh, classification.sh, metrics_extraction&test.sh, and Figures&Tables.sh) as described in the next sections.

## Selecting datasets (dataset_selection.sh)
1. Running "dataset_selection.sh" aims at extracting (for shotgun data) from the original [relative abundance input file](https://github.com/RGilib/Host-phenotype-classification-from-human-metagenomes-is-more-driven-from-presence-than-abundance-of-/blob/main/tutorial_github/data/shotgun/profiles_metadata_table.txt) multiple data files in function of feature type (i.e., relative abundance vs presence/absence), taxonomic level (from species to order level), and dataset name. For 16s rRNA data, all input data are already provided.
2. After running "dataset_selection.sh", data/ will contain multiple subfolder/files structured as data/<sequencing_type>/<feature_type>/<taxonomic_level>/<dataset_name>.txt, where:
- <sequencing_type> = {shotgun, 16s};
- <feature_type> = {abundance, bool0, bool01, bool001, bool0001, bool00001};
- <taxonomic_level> = {species, genus, family, order};
- <dataset_name>: taxonomic profiles having only samples from the specified dataset.

## Identifying biomarkers (biomarkers.sh)
1. Executing "biomarkers.sh" has the purpose of identifying biomarkers through statistical testing from multiple data files in function of sequencing type (shotgun vs 16s), feature type (i.e., relative abundance vs presence/absence), taxonomic level (from species to order level), and dataset name.
2. Output of "biomarkers.sh" will be stored as results/biomarkers/<sequencing_type>/<feature_type>/<taxonomic_level>/<dataset_name>.csv.

## Running prediction analyses (classification.sh, metrics_extraction&test.sh)
1. Running "classification.sh" aims at building classification models from multiple data files in function of sequencing type (shotgun vs 16s), classifier type, feature type (i.e., relative abundance vs presence/absence), taxonomic level (from species to order level), and dataset name. We note that classification on 16s data is performed using the script 'classification_16s.py' (i.e., a slighlty modified version of 'classification.py') to deal with this kind of data.
2. Output of "classification.sh" will be stored as results/classification/<sequencing_type>/<classifier_type>/<feature_type>/<taxonomic_level>/<dataset_name>*.
3. Additionally, meta-analysis in a cross-study setting for colorectal cancer datasets will be saved in /results/classification/shotgun/lodo.

## Generate figures and tables (Figures&Tables.sh)
1. By executing Figures&Tables.sh, we generate all the figures and tables presented in the paper. Output files are saved in results/fig_and_tables.
2. The intermediate input files necessary to execute the script 'Figures&Tables.sh' are already saved in the folder here available in GitHub as backup. So in practice, it can be run without the need to running the previous bash script.

For any comments or questions please [contact us](mailto:renato.gilberti@unina.it,edoardo.pasolli@unina.it).