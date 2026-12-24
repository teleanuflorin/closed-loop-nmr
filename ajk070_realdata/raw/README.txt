AJK-070
=======

Structure (SMILES): C=CC(=O)c1cnc(Cl)nc1C=C
Source: compound S80 of Kerckhoffs et al. (Nat. Chem. 2026)

The structure is the one reported in the SI volume of NMR spectra and
synthetic procedures, after the corrections described in the paper.

NMR acquisitions
----------------

Folder        Experiment            Pulse program   Solvent  Temp.  Field    Name in SI vols 1-2
------------  --------------------  --------------  -------  -----  -------  -------------------
nmr/01-1H/    1H                    zg30            CDCl3    298 K  600 MHz  measurement-01
nmr/02-COSY/  1H-1H COSY            cosygpppqf      CDCl3    298 K  600 MHz  measurement-02
nmr/03-HSQC/  1H-13C HSQC (edited)  hsqcedetgpsp.3  CDCl3    298 K  600 MHz  measurement-03
nmr/04-HMBC/  1H-13C HMBC           hmbcgpl2ndqf    CDCl3    298 K  600 MHz  measurement-04
nmr/05-13C/   13C                   zgpg30          CDCl3    298 K  151 MHz  measurement-05
nmr/06-HSQC/  1H-13C HSQC (edited)  hsqcedetgpsp.3  CDCl3    298 K  600 MHz  measurement-06
nmr/07-HMBC/  1H-13C HMBC           hmbcgpl2ndqf    CDCl3    298 K  600 MHz  measurement-07

Each NMR folder is a Bruker data set: raw time-domain data (fid for 1D, ser
for 2D), acquisition parameters (acqus) and, where present, the processed
spectrum and processing parameters in pdata/1/. Folder numbers follow the
original folder order, and the folder name gives the experiment. The last
column gives the folder name the agent saw in the characterisation runs of SI
volumes 1 and 2; '-' marks acquisitions that were not part of those runs.

Other data
----------

- hrms/: high-resolution mass spectrum.

Note
----

The processed spectra in stored-view-*.npy were recovered from saved views.
They are scaled and clipped, so peak heights and integrals are not
proportional to signal intensity. Reprocess from fid or ser for quantitative
work. Files named *-report.pdf are instrument reports. HRMS reports show the
measured and theoretical spectra.

Used in
-------

- SI volumes 1 and 2: characterisation from NMR data
- SI volume 3: case study 3, stages 1, 2
- SI volume 4: investigations 1, 3, 13
