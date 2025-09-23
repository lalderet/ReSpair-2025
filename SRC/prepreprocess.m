clear 
close all

%% pre - preprocessing
% this script runs two scripts that may not be needed to run all the time
%% remove data from dt.cc if it can't be used
run shortendtcc.m
%this script takes dt_long.cc and removes any pair with less than 5
%observations, this parameters can be changed inside the script. Using less
%than 5 observations is likely to cause bad linking in the final catalog.
%reads in dt_long.cc and saves. dt.cc

%%
run reindext_dtcc.m
% IF the indexing in the catalog file (catalog.txt) last column isn't the
% represented by sequential ids, 1,2,3,4 etc then this file will change
% dt.cc to dt_new.cc where the ids reference a 1,2,3,... order it also
% exports catalog_new.txt where the last colume has now 1,2,3,4 ID indexing
% (also the line numbers). This make the indexing later simpler.

clear
