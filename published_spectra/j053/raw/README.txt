J-053
=====

Structure (SMILES): CC1=CC[C@@H](O)[C@]2(C)CCC3=C(C)[C@@H](O)C[C@H](C(=O)[C@@H]12)C3(C)C |o1:4,6,13,16,19|
Source: a sample from Fernández Rodríguez (DPhil thesis, Oxford, 2017)

The structure is the one reported in the SI volume of NMR spectra and
synthetic procedures, after the corrections described in the paper.

NMR acquisitions
----------------

Folder                   Experiment            Pulse program   Solvent  Temp.  Field    Name in SI vols 1-2     
-----------------------  --------------------  --------------  -------  -----  -------  ------------------------
nmr/series-01/01-1H/     1H                    zg30            CDCl3    298 K  500 MHz  series-01/measurement-01
nmr/series-01/02-COSY/   1H-1H COSY            cosygpqf45      CDCl3    298 K  500 MHz  series-01/measurement-02
nmr/series-01/03-HSQC/   1H-13C HSQC (edited)  hsqcedetgpsp.3  CDCl3    298 K  500 MHz  series-01/measurement-03
nmr/series-01/04-13C/    13C                   zgpg30          CDCl3    298 K  126 MHz  series-01/measurement-04
nmr/series-01/05-HMBC/   1H-13C HMBC           hmbcgpl2ndqf    CDCl3    298 K  500 MHz  series-01/measurement-05
nmr/series-02/01-1H/     1H                    zg30            CDCl3    298 K  500 MHz  series-02/measurement-01
nmr/series-02/02-NOESY/  1H-1H NOESY           noesygpph       CDCl3    298 K  500 MHz  series-02/measurement-02

Each NMR folder is a Bruker data set: raw time-domain data (fid for 1D, ser
for 2D), acquisition parameters (acqus) and, where present, the processed
spectrum and processing parameters in pdata/1/. Folder numbers follow the
original folder order, and the folder name gives the experiment. The last
column gives the folder name the agent saw in the characterisation runs of SI
volumes 1 and 2; '-' marks acquisitions that were not part of those runs.

Used in
-------

- SI volumes 1 and 2: characterisation from NMR data
- SI volume 3: case study 7, stages 1, 2
- SI volume 4: investigations 21, 79
