# Fungal species for plexembler: the curated list

The species of ENA whose public reads can run through plexembler, as found on
30 November 2026, in two groups:

- **A**: nanopore reads, and Hi-C and/or WGS pairs, of **one BioSample**: the
  isolate's own data only. RNA-seq when there is some of the same BioSample,
  study or strain.
- **B**: species with **no assembly in NCBI**, with nanopore reads and Hi-C
  and/or WGS pairs of the species, of any strain (each mismatch noted).

Each species is in one pool of species of other genera, of similar genome sizes
and with the same libraries. How the list was made, and how to run a pool, are
in [README.md](README.md); the same data as tables are `catalog.tsv` (a
species a row), `runs.tsv` (a run a row) and `pools.tsv`.

## In numbers

- **447 species in 99 pools**, 12 more listed but left out (below).
- Group A (nanopore and Hi-C and/or WGS of one BioSample): 438 species; group B (no NCBI assembly of the species): 56, 47 of them in A too.
- Hi-C: 28 species; WGS: 436; RNA-seq: 98.
- Chemistry: 80 R10.4.1, 293 R9, 74 left to the pipeline (`NA`).
- Phyla: Ascomycota 317, Basidiomycota 104, Mortierellomycota 8, Microsporidia 6, Mucoromycota 5, Chytridiomycota 2, Glomeromycota 1, Entomophthoromycota 1, Blastocladiomycota 1, unclassified 1, Kickxellomycota 1.
- Papers: 360 species have at least one paper behind their data; 341 references.
- Download: 1427 GB for every pool, 14 GB for the median pool.

## The pools

Pools come in three tiers: the main pools, by library type; pools of genomes
over 100 Mb (`big-`); and pools of species whose reads likely hold a host's DNA
(`host-`). A pool's Hi-C library is one library a restriction enzyme set
(`hic-dpnii`, `hic-dpnii-hinfi`, `hic-msei`, `hic-none`) when its species' Hi-C
used different enzymes.

| Pool | Libraries | Species | Genomes (Mb) | Download (GB) |
|---|---|---|---|---|
| [hwr-01](#hwr-01) | Hi-C+WGS+RNA-seq | Ccer, Cfru, Foxy, Gesc, Pstr, Pxin | 41.5–89.5 | 49.8 |
| [hw-01](#hw-01) | Hi-C+WGS | Keur, MorcSp2018W30, Simb | 22.8–52 | 11.9 |
| [hw-02](#hw-02) | Hi-C+WGS | Gapp, Mruf, Tcor | 38.6–57.3 | 17.4 |
| [hw-03](#hw-03) | Hi-C+WGS | Glin, Kman, Msex | 22.8–53.3 | 14.5 |
| [hr-01](#hr-01) | Hi-C+RNA-seq | Bden, Hocc, Vboh | 12.3–44.5 | 8.7 |
| [hr-02](#hr-02) | Hi-C+RNA-seq | Slat, Vcon | 41.4–45.3 | 10.4 |
| [h-01](#h-01) | Hi-C | Bcal, Gbot, Lque, Wcan | 11–12.4 | 4.6 |
| [wr-01](#wr-01) | WGS+RNA-seq | Bcus, Dzey, Kpha, Masi, Sbac | 9.2–10.7 | 7.2 |
| [wr-02](#wr-02) | WGS+RNA-seq | Clus, Lpar, Mser, Pklu, Seub | 10.9–12.9 | 8 |
| [wr-03](#wr-03) | WGS+RNA-seq | Calb, Caur, Muni, Sjap, Spar | 12–14.3 | 8.7 |
| [wr-04](#wr-04) | WGS+RNA-seq | Lbei, Mhum, Scra, Skud, Ssti | 11.9–15.4 | 9.6 |
| [wr-05](#wr-05) | WGS+RNA-seq | Cspe, Mcap, MetsSpNBRC1150, Pphy, Skan | 16.3–19.5 | 9.7 |
| [wr-06](#wr-06) | WGS+RNA-seq | Ccav, Jpal, MetscSpNBRC11502, Mfun, Ylip | 16.3–20.5 | 11.2 |
| [wr-07](#wr-07) | WGS+RNA-seq | CutaSpHIS471, Jang, Msua, Ocor, Sppar | 20.6–24.4 | 12.3 |
| [wr-08](#wr-08) | WGS+RNA-seq | Ache, Apul, Smus, Sros, Zcul | 22.5–29.8 | 14.7 |
| [wr-09](#wr-09) | WGS+RNA-seq | Afis, Cfim, Mcir, Pdis, PithSpSM2023a | 30.8–33.9 | 17.6 |
| [wr-10](#wr-10) | WGS+RNA-seq | Ceuc, Hcap, Mind, MortSpNG0101, Pbig, Pvit | 30.7–39.2 | 23.7 |
| [wr-11](#wr-11) | WGS+RNA-seq | Apuu, Bory, Fpse, MortSpNG0110, Pllin, Svir | 34.3–39.2 | 23.1 |
| [wr-12](#wr-12) | WGS+RNA-seq | Afla, Ccin, Fven, MortSpBG0511, Plin, Pvag | 37.7–39.2 | 25.1 |
| [wr-13](#wr-13) | WGS+RNA-seq | Anig, Cjan, Lfin, MortSpBG0504, Tsim | 35.7–40.1 | 21.6 |
| [wr-14](#wr-14) | WGS+RNA-seq | Aaur, Epar, Fave, MortSpSJ0107, Pory | 39.2–43.1 | 23.6 |
| [wr-15](#wr-15) | WGS+RNA-seq | Aaru, Bnep, Coll, MortSpSJ0101, Msul | 39.2–51.6 | 22.6 |
| [wr-16](#wr-16) | WGS+RNA-seq | AlteSpsectUndi, Csco, Ffal, MortSpNG0112, Pmay | 39.2–74.5 | 28.2 |
| [w-01](#w-01) | WGS | Huva, Mpsi, Opol, Tdel, Wich | 8.2–9.5 | 3.7 |
| [w-02](#w-02) | WGS | Hmol, Kpas, Mequ, Tglo, Wmel | 7.8–9.7 | 4 |
| [w-03](#w-03) | WGS | Bnan, Hmen, MalaSpCBS17886, Mcar, Zrou | 9.3–10.4 | 4.2 |
| [w-04](#w-04) | WGS | Hopu, Mbra, Pkud, Tque, Yjar | 8–10.8 | 4.6 |
| [w-05](#w-05) | WGS | Hgui, Kmar, Lathe, Maru, Zflo | 7.3–11 | 4.1 |
| [w-06](#w-06) | WGS | BarnSpNCYC4493, Bnaa, DebaSpJAC2022a, Hval, Wvar | 11.1–11.3 | 4.5 |
| [w-07](#w-07) | WGS | Hosm, Icor, Kcap, Lnot, Pman | 11.3–11.9 | 4.9 |
| [w-08](#w-08) | WGS | Hvin, Iver, Lspa, Pocc, Scap | 11.7–12.1 | 4.3 |
| [w-09](#w-09) | WGS | Dhan, Kqin, Nbra, Pfab, Tony | 12.2–12.4 | 5.6 |
| [w-10](#w-10) | WGS | Hbur, Kdel, Ngla, PhafSpUCD2329, Slud | 12.4–12.7 | 5 |
| [w-11](#w-11) | WGS | Bari, Bbru, Kflu, Lthe, Wsol | 12.7–13.2 | 5.3 |
| [w-12](#w-12) | WGS | Apin, Bano, Drug, Psyl, SaccSpB70791 | 13.3–13.6 | 6.4 |
| [w-13](#w-13) | WGS | Ahet, Cang, Dcat, Fsak, Tbla | 13.7–14.7 | 6 |
| [w-14](#w-14) | WGS | Cdeu, Mcla, MetscSpNBRC1150, Rsph, Sver | 15.5–17.6 | 7.5 |
| [w-15](#w-15) | WGS | Cdec, KwonSpDSM27419, Lmar, Mant, MicrSpJL201 | 17.6–19.1 | 7.3 |
| [w-16](#w-16) | WGS | Apan, CrypSpNCYC1536, Pfru, Rdai, Vcar | 18.6–19.4 | 7.2 |
| [w-17](#w-17) | WGS | Bade, Cden, MetsSpJCM33374, Nliq, Rara | 19.1–20.1 | 7.6 |
| [w-18](#w-18) | WGS | Cneo, Knew, MicrSpJL221, Naur, Reve | 18.9–20.5 | 8.6 |
| [w-19](#w-19) | WGS | CrypSpDSM10835, Mpar, Nalb, Rtor, TeunSpx | 18.6–21.2 | 8.9 |
| [w-20](#w-20) | WGS | Cgat, CystSpDBVPG794, Kpin, Nade, Rpac | 18.4–21.6 | 9.2 |
| [w-21](#w-21) | WGS | CrypSpDSM10454, Csan, Isin, Kfic, Rgra | 18.6–25.2 | 10 |
| [w-22](#w-22) | WGS | CrypSpDSM11120, Kshi, Rmuc, UmbeSpWA50703, Valb | 18.6–22.9 | 7.6 |
| [w-23](#w-23) | WGS | Ctet, KwonSpJL210, Mker, Rdio, Smil | 17.8–24.9 | 9.4 |
| [w-24](#w-24) | WGS | Kend, LeotSpStyx10C1, Msco, Pcha, Rkra | 22.2–27.6 | 11.6 |
| [w-25](#w-25) | WGS | Brou, Ksha, Rmic, Rpal, Tmar | 20.9–28.2 | 8.8 |
| [w-26](#w-26) | WGS | Afum, KwonSpCBS6097, Loff, Mrrob, Pthe | 26.1–29.5 | 10.6 |
| [w-27](#w-27) | WGS | Abis, Anid, KwonSpCBS9459, Ocam, Pbra | 25.2–30.4 | 11.5 |
| [w-28](#w-28) | WGS | Aspi, Ayam, Kova, Nbar, Pste | 24.9–31.5 | 13.5 |
| [w-29](#w-29) | WGS | Cgly, DidySpIMI35509, Kbes, Ptet, SchiSpGE2024c | 24.6–31.9 | 14.3 |
| [w-30](#w-30) | WGS | Kdej, Ppau, Prub, PseuSpGd267, SchiSpGE2024f | 23.9–32.6 | 12.8 |
| [w-31](#w-31) | WGS | Asol, Bbas, Dcon, KwonSpB9012, Pexp | 23–32.8 | 14.5 |
| [w-32](#w-32) | WGS | Aqua, Ccat, Kbot, PeniSpF50, VictSpMUT5898 | 23–33 | 14.7 |
| [w-33](#w-33) | WGS | Araur, KwonSpJL263, PeniSpF51, SchiSpGE2024d, VictSpMUT5937 | 22.8–33.8 | 13.4 |
| [w-34](#w-34) | WGS | Aalt, FungSpIPVF433, KwonSpDSM10320, Mgel, PeniSpF22024 | 22.8–34.2 | 14.1 |
| [w-35](#w-35) | WGS | Agai, Pbel, Pscl, TalaSpF31, Tree | 33.9–34.8 | 13 |
| [w-36](#w-36) | WGS | Aten, Ncav, Pcom, PeniSpD9, Vdah | 34.3–35.1 | 14.9 |
| [w-37](#w-37) | WGS | Atub, Fmon, Gsmi, Pdes, Popse | 35–35.3 | 15.2 |
| [w-38](#w-38) | WGS | Cnic, Mpse, Ppse, Ptak, SchiSpPSN970As | 34.8–35.7 | 16 |
| [w-39](#w-39) | WGS | CephSpMUT6686, Dker, MycoSpx, Ngae, Pans | 34.6–36.4 | 14.1 |
| [w-40](#w-40) | WGS | Cbet, Ccol, Fgra, Mmaj, Podpseu | 36.1–36.5 | 15.7 |
| [w-41](#w-41) | WGS | Cban, Fcer, Lpro, Mniv, SchiSpGE2024q | 36.6–37 | 17.1 |
| [w-42](#w-42) | WGS | Aluc, Dsap, Epus, Mbru, Tcap | 37.1–38.1 | 15.8 |
| [w-43](#w-43) | WGS | Aory, Etyp, Psem, PseuSpx, Tgam | 37.9–39.1 | 17.6 |
| [w-44](#w-44) | WGS | Apse, Dvar, Hohi, Hsem, Tdis | 38.8–39.5 | 17.8 |
| [w-45](#w-45) | WGS | Apar, Mfah, Pdal, Saur, Ztri | 38.6–39.7 | 15.4 |
| [w-46](#w-46) | WGS | Aafl, Hinv, Msuc, Rsol, Tafr | 37.8–40.7 | 17 |
| [w-47](#w-47) | WGS | Arab, Heri, Hygui, KalmSpIMI36720, Nfag | 40.6–42.8 | 16.6 |
| [w-48](#w-48) | WGS | Ffuj, Mmar, Mrob, Rarr, Sapi | 42.8–43.8 | 17.6 |
| [w-49](#w-49) | WGS | Asub, Fpro, More, Pgri, VentSpKMAF11 | 44.2–44.6 | 20.5 |
| [w-50](#w-50) | WGS | Asvic, Fmus, Frim, Htex, Veff | 44–45.8 | 19.4 |
| [w-51](#w-51) | WGS | Ebro, Fpoa, Gmul, Pcya, Psco | 43.9–47.5 | 19 |
| [w-52](#w-52) | WGS | Fmet, Hwer, PeroSp2Styx25C, Pmal, Srug | 46.9–48.8 | 19.2 |
| [w-53](#w-53) | WGS | Cfio, Facu, HyalSpY32026, Mexi, Mpha, Pruw | 46.7–56.1 | 24.1 |
| [w-54](#w-54) | WGS | Avic, Fker, HyalSpY42026, MorcSp2016103, Nhom, Prav | 49.5–56.1 | 23.8 |
| [w-55](#w-55) | WGS | Daus, Dcor, Fsin, HyalSpY122026, MorcSp201657, ParaSpXJ0827 | 46.7–56.1 | 26.9 |
| [w-56](#w-56) | WGS | Cele, Dcuc, Fpet, HyalSpY92026, MorcSp2015shan | 46.7–57 | 21.1 |
| [w-57](#w-57) | WGS | Clin, Fneo, HyalSpY12026, MorcSp2018W22B | 53.9–56.1 | 19.1 |
| [w-58](#w-58) | WGS | HyalSpY22026, MorcSp201641, Shir | 55–56.1 | 14.7 |
| [w-59](#w-59) | WGS | Alat, Flic, HyalSpY142026, MorcSp2015Win8, Mten | 46.7–65.9 | 22.9 |
| [w-60](#w-60) | WGS | Dvac, Fwal, HyalSpY132026, LabuSpR221, MorcSp2018W26 | 46.7–64 | 24.8 |
| [w-61](#w-61) | WGS | Fsut, Gjun, HyalSpY112026, MorcSp201672, Pcae | 46.7–59.8 | 23.4 |
| [w-62](#w-62) | WGS | Fsol, HyalSpY102026, MorcSp20149hei, Pmah, Pzap | 52.7–59 | 22.6 |
| [w-63](#w-63) | WGS | Cglo, Fnem, HyalSpY62026, MorcSp2018W45, Prhi | 52.8–57.8 | 25.5 |
| [w-64](#w-64) | WGS | HyalSpY82026, MorcSp201650, Pazu | 55.4–78 | 15.6 |
| [w-65](#w-65) | WGS | HyalSpY72026, MorcSp2018W38C, Pall | 55.8–75.6 | 16.3 |
| [w-66](#w-66) | WGS | CaloSp1342022, Cech, HyalSpY52026, MorcSp2018W16, RhexSpx | 56.1–62.7 | 23.5 |
| [big-hwr-01](#big-hwr-01) | Hi-C+WGS+RNA-seq | Ptri | 122.3–122.3 | 15.1 |
| [big-hwr-02](#big-hwr-02) | Hi-C+WGS+RNA-seq | Pgra | 176.2–176.2 | 24.3 |
| [big-hr-01](#big-hr-01) | Hi-C+RNA-seq | Rirr | 146.8–146.8 | 14.7 |
| [big-h-01](#big-h-01) | Hi-C | Phor | 161.4–161.4 | 9.3 |
| [big-w-01](#big-w-01) | WGS | Aano, Pxan | 157.4–342.4 | 42 |
| [host-wr-01](#host-wr-01) | WGS+RNA-seq | PneuSpmacacae | 8.3–8.3 | 1.1 |
| [host-w-01](#host-w-01) | WGS | Ecun | 2.5–2.5 | 0.2 |
| [host-w-02](#host-w-02) | WGS | Ehel, Vbom | 2.3–5.5 | 0.7 |
| [host-w-03](#host-w-03) | WGS | Bdap, Eint, Gple | 2.2–16.7 | 2.7 |
| [host-w-04](#host-w-04) | WGS | Mcic | 1127.7–1127.7 | 40.3 |

## Every species

| Species | ID | Group | Pool | Hi-C | WGS | RNA-seq |
|---|---|---|---|---|---|---|
| *Agaricus bisporus* | Abis | A | [w-27](#w-27) |  | yes |  |
| *Agaricus subrufescens* | Asub | A | [w-49](#w-49) |  | yes |  |
| *Albophoma yamanashiensis* | Ayam | A | [w-28](#w-28) |  | yes |  |
| *Alternaria alternata* | Aalt | A | [w-34](#w-34) |  | yes |  |
| *Alternaria gaisen* | Agai | A | [w-35](#w-35) |  | yes |  |
| *Alternaria solani* | Asol | A | [w-31](#w-31) |  | yes |  |
| *Alternaria sp. 'sect. Undifilum'* | AlteSpsectUndi | A | [wr-16](#wr-16) |  | yes | yes |
| *Alternaria tenuissima* | Aten | A | [w-36](#w-36) |  | yes |  |
| *Anisogramma anomala* | Aano | A | [big-w-01](#big-w-01) |  | yes |  |
| *Anthracocystis panici-leucophaei* | Apan | A | [w-16](#w-16) |  | yes |  |
| *Apiospora arundinis* | Aaru | A | [wr-15](#wr-15) |  | yes | yes |
| *Arachnopeziza aurata* | Aaur | A | [wr-14](#wr-14) |  | yes | yes |
| *Arcopilus aureus* | Araur | A | [w-33](#w-33) |  | yes |  |
| *Arxiozyma heterogenica* | Ahet | A | [w-13](#w-13) |  | yes |  |
| *Arxiozyma pintolopesii* | Apin | A | [w-12](#w-12) |  | yes |  |
| *Ascochyta rabiei* | Arab | A | [w-47](#w-47) |  | yes |  |
| *Ascochyta viciae* | Avic | A | [w-54](#w-54) |  | yes |  |
| *Ascochyta viciae-villosae* | Asvic | A | [w-50](#w-50) |  | yes |  |
| *Aspergillus aflatoxiformans* | Aafl | A | [w-46](#w-46) |  | yes |  |
| *Aspergillus chevalieri* | Ache | A | [wr-08](#wr-08) |  | yes | yes |
| *Aspergillus fischeri* | Afis | A | [wr-09](#wr-09) |  | yes | yes |
| *Aspergillus flavus* | Afla | A | [wr-12](#wr-12) |  | yes | yes |
| *Aspergillus fumigatus* | Afum | A | [w-26](#w-26) |  | yes |  |
| *Aspergillus latus* | Alat | A | [w-59](#w-59) |  | yes |  |
| *Aspergillus luchuensis* | Aluc | A | [w-42](#w-42) |  | yes |  |
| *Aspergillus nidulans* | Anid | A | [w-27](#w-27) |  | yes |  |
| *Aspergillus niger* | Anig | A | [wr-13](#wr-13) |  | yes | yes |
| *Aspergillus oryzae* | Aory | A | [w-43](#w-43) |  | yes |  |
| *Aspergillus parasiticus* | Apar | A | [w-45](#w-45) |  | yes |  |
| *Aspergillus pseudotamarii* | Apse | A | [w-44](#w-44) |  | yes |  |
| *Aspergillus puulaauensis* | Apuu | A | [wr-11](#wr-11) |  | yes | yes |
| *Aspergillus quadrilineatus* | Aqua | A | [w-32](#w-32) |  | yes |  |
| *Aspergillus spinulosporus* | Aspi | A | [w-28](#w-28) |  | yes |  |
| *Aspergillus tubingensis* | Atub | A | [w-37](#w-37) |  | yes |  |
| *Aureobasidium pullulans* | Apul | A | [wr-08](#wr-08) |  | yes | yes |
| *Barnettozyma californica* | Bcal | A | [h-01](#h-01) | yes |  |  |
| *Barnettozyma sp. NCYC 4493* | BarnSpNCYC4493 | A | [w-06](#w-06) |  | yes |  |
| *Batrachochytrium dendrobatidis* | Bden | A | [hr-01](#hr-01) | yes |  | yes |
| *Beauveria bassiana* | Bbas | A | [w-31](#w-31) |  | yes |  |
| *Berkeleyomyces rouxiae* | Brou | A | [w-25](#w-25) |  | yes |  |
| *Bifiguratus adelaidae* | Bade | A | [w-17](#w-17) |  | yes |  |
| *Binucleata daphniae* | Bdap | A | [host-w-03](#host-w-03) |  | yes |  |
| *Bipolaris oryzae* | Bory | A | [wr-11](#wr-11) |  | yes | yes |
| *Blastobotrys aristatus* | Bari | A | [w-11](#w-11) |  | yes |  |
| *Brettanomyces anomalus* | Bano | A | [w-12](#w-12) |  | yes |  |
| *Brettanomyces bruxellensis* | Bbru | A | [w-11](#w-11) |  | yes |  |
| *Brettanomyces custersianus* | Bcus | A | [wr-01](#wr-01) |  | yes | yes |
| *Brettanomyces naardenensis* | Bnaa | A | [w-06](#w-06) |  | yes |  |
| *Brettanomyces nanus* | Bnan | A | [w-03](#w-03) |  | yes |  |
| *Brunneochlamydosporium nepalense* | Bnep | A | [wr-15](#wr-15) |  | yes | yes |
| *Calonectria sp. 134-2022* | CaloSp1342022 | A | [w-66](#w-66) |  | yes |  |
| *Candida albicans* | Calb | A | [wr-03](#wr-03) |  | yes | yes |
| *Candida sanyaensis* | Csan | A | [w-21](#w-21) |  | yes |  |
| *Candidozyma auris* | Caur | A | [wr-03](#wr-03) |  | yes | yes |
| *Cephalotrichum sp. MUT 6686* | CephSpMUT6686 | A+B | [w-39](#w-39) |  | yes |  |
| *Ceratobasidium cereale* | Ccer | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Ceratocystis eucalypticola* | Ceuc | A | [wr-10](#wr-10) |  | yes | yes |
| *Ceratocystis fimbriata* | Cfim | A | [wr-09](#wr-09) |  | yes | yes |
| *Cercospora beticola* | Cbet | A | [w-40](#w-40) |  | yes |  |
| *Cercospora janseana* | Cjan | A | [wr-13](#wr-13) |  | yes | yes |
| *Cercospora nicotianae* | Cnic | A | [w-38](#w-38) |  | yes |  |
| *Cladophialophora bantiana* | Cban | A | [w-41](#w-41) |  | yes |  |
| *Clathrus columnatus* | Ccol | A | [w-40](#w-40) |  | yes |  |
| *Clavispora lusitaniae* | Clus | A | [wr-02](#wr-02) |  | yes | yes |
| *Colletotrichum echinochloae* | Cech | A | [w-66](#w-66) |  | yes |  |
| *Colletotrichum eleusines* | Cele | A | [w-56](#w-56) |  | yes |  |
| *Colletotrichum fioriniae* | Cfio | A | [w-53](#w-53) |  | yes |  |
| *Colletotrichum fructicola* | Cfru | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Colletotrichum gloeosporioides* | Cglo | A | [w-63](#w-63) |  | yes |  |
| *Colletotrichum lini* | Clin | A | [w-57](#w-57) |  | yes |  |
| *Colletotrichum scovillei* | Csco | A | [wr-16](#wr-16) |  | yes | yes |
| *Coniothyrium glycines* | Cgly | A | [w-29](#w-29) |  | yes |  |
| *Coprinopsis cinerea* | Ccin | A | [wr-12](#wr-12) |  | yes | yes |
| *Cordyceps cateniannulata* | Ccat | A | [w-32](#w-32) |  | yes |  |
| *Cryptococcus decagattii* | Cdec | A | [w-15](#w-15) |  | yes |  |
| *Cryptococcus deneoformans* | Cden | A | [w-17](#w-17) |  | yes |  |
| *Cryptococcus deuterogattii* | Cdeu | A | [w-14](#w-14) |  | yes |  |
| *Cryptococcus gattii* | Cgat | A | [w-20](#w-20) |  | yes |  |
| *Cryptococcus neoformans* | Cneo | A | [w-18](#w-18) |  | yes |  |
| *Cryptococcus sp. DSM 104549* | CrypSpDSM10454 | A | [w-21](#w-21) |  | yes |  |
| *Cryptococcus sp. DSM 108352* | CrypSpDSM10835 | A+B | [w-19](#w-19) |  | yes |  |
| *Cryptococcus sp. DSM 111204* | CrypSpDSM11120 | A+B | [w-22](#w-22) |  | yes |  |
| *Cryptococcus sp. NCYC 1536* | CrypSpNCYC1536 | A+B | [w-16](#w-16) |  | yes |  |
| *Cryptococcus tetragattii* | Ctet | A | [w-23](#w-23) |  | yes |  |
| *Cutaneotrichosporon cavernicola* | Ccav | A | [wr-06](#wr-06) |  | yes | yes |
| *Cutaneotrichosporon sp. HIS471* | CutaSpHIS471 | A | [wr-07](#wr-07) |  | yes | yes |
| *Cutaneotrichosporon spelunceum* | Cspe | A | [wr-05](#wr-05) |  | yes | yes |
| *Cyathus olla* | Coll | A | [wr-15](#wr-15) |  | yes | yes |
| *Cystobasidium sp. DBVPG 7947* | CystSpDBVPG794 | A+B | [w-20](#w-20) |  | yes |  |
| *Debaryomyces hansenii* | Dhan | A | [w-09](#w-09) |  | yes |  |
| *Debaryomycetaceae sp. JAC-2022a* | DebaSpJAC2022a | A | [w-06](#w-06) |  | yes |  |
| *Diaporthe australafricana* | Daus | A | [w-55](#w-55) |  | yes |  |
| *Diaporthe cucurbitae* | Dcuc | A+B | [w-56](#w-56) |  | yes |  |
| *Diaporthe vaccinii* | Dvac | A | [w-60](#w-60) |  | yes |  |
| *Didymella keratinophila* | Dker | A | [w-39](#w-39) |  | yes |  |
| *Didymella sp. IMI 355093* | DidySpIMI35509 | A | [w-29](#w-29) |  | yes |  |
| *Didymosphaeria variabile* | Dvar | A | [w-44](#w-44) |  | yes |  |
| *Diplocarpon coronariae* | Dcor | A | [w-55](#w-55) |  | yes |  |
| *Diplodia sapinea* | Dsap | A | [w-42](#w-42) |  | yes |  |
| *Diutina catenulata* | Dcat | A | [w-13](#w-13) |  | yes |  |
| *Diutina rugosa* | Drug | A | [w-12](#w-12) |  | yes |  |
| *Drechmeria coniospora* | Dcon | A | [w-31](#w-31) |  | yes |  |
| *Dujonia zeylanoides* | Dzey | A | [wr-01](#wr-01) |  | yes | yes |
| *Encephalitozoon cuniculi* | Ecun | A | [host-w-01](#host-w-01) |  | yes |  |
| *Encephalitozoon hellem* | Ehel | A | [host-w-02](#host-w-02) |  | yes |  |
| *Encephalitozoon intestinalis* | Eint | A | [host-w-03](#host-w-03) |  | yes |  |
| *Endocarpon pusillum* | Epus | A | [w-42](#w-42) |  | yes |  |
| *Entomortierella parvispora* | Epar | A | [wr-14](#wr-14) |  | yes | yes |
| *Epichloe bromicola* | Ebro | A | [w-51](#w-51) |  | yes |  |
| *Epichloe typhina* | Etyp | A | [w-43](#w-43) |  | yes |  |
| *Fermentozyma sake* | Fsak | A | [w-13](#w-13) |  | yes |  |
| *Fonsecaea monophora* | Fmon | A | [w-37](#w-37) |  | yes |  |
| *Fulvifomes rimosus* | Frim | A | [w-50](#w-50) |  | yes |  |
| *Fusarium acuminatum* | Facu | A | [w-53](#w-53) |  | yes |  |
| *Fusarium avenaceum* | Fave | A | [wr-14](#wr-14) |  | yes | yes |
| *Fusarium cerealis* | Fcer | A | [w-41](#w-41) |  | yes |  |
| *Fusarium falciforme* | Ffal | A | [wr-16](#wr-16) |  | yes | yes |
| *Fusarium fujikuroi* | Ffuj | A | [w-48](#w-48) |  | yes |  |
| *Fusarium graminearum* | Fgra | A | [w-40](#w-40) |  | yes |  |
| *Fusarium keratoplasticum* | Fker | A | [w-54](#w-54) |  | yes |  |
| *Fusarium lichenicola* | Flic | A+B | [w-59](#w-59) |  | yes |  |
| *Fusarium metavorans* | Fmet | A | [w-52](#w-52) |  | yes |  |
| *Fusarium musae* | Fmus | A | [w-50](#w-50) |  | yes |  |
| *Fusarium nematophilum* | Fnem | A | [w-63](#w-63) |  | yes |  |
| *Fusarium neocosmosporiellum* | Fneo | A | [w-57](#w-57) |  | yes |  |
| *Fusarium oxysporum* | Foxy | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Fusarium petroliphilum* | Fpet | A+B | [w-56](#w-56) |  | yes |  |
| *Fusarium poae* | Fpoa | A | [w-51](#w-51) |  | yes |  |
| *Fusarium proliferatum* | Fpro | A | [w-49](#w-49) |  | yes |  |
| *Fusarium pseudograminearum* | Fpse | A | [wr-11](#wr-11) |  | yes | yes |
| *Fusarium sinense* | Fsin | A+B | [w-55](#w-55) |  | yes |  |
| *Fusarium solani* | Fsol | A | [w-62](#w-62) |  | yes |  |
| *Fusarium suttonianum* | Fsut | A+B | [w-61](#w-61) |  | yes |  |
| *Fusarium venenatum* | Fven | A | [wr-12](#wr-12) |  | yes | yes |
| *Fusarium waltergamsii* | Fwal | A+B | [w-60](#w-60) |  | yes |  |
| *Ganoderma applanatum* | Gapp | A+B | [hw-02](#hw-02) | yes | yes |  |
| *Ganoderma lingzhi* | Glin | A | [hw-03](#hw-03) | yes | yes |  |
| *Ganoderma multipileum* | Gmul | A | [w-51](#w-51) |  | yes |  |
| *Glugea plecoglossi* | Gple | A | [host-w-03](#host-w-03) |  | yes |  |
| *Gnomoniopsis smithogilvyi* | Gsmi | A | [w-37](#w-37) |  | yes |  |
| *Gotozyma botsteinii* | Gbot | A | [h-01](#h-01) | yes |  |  |
| *Gymnopilus junonius* | Gjun | A | [w-61](#w-61) |  | yes |  |
| *Gyromitra esculenta* | Gesc | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Hanseniaspora guilliermondii* | Hgui | A | [w-05](#w-05) |  | yes |  |
| *Hanseniaspora menglaensis* | Hmen | A | [w-03](#w-03) |  | yes |  |
| *Hanseniaspora mollemarum* | Hmol | A | [w-02](#w-02) |  | yes |  |
| *Hanseniaspora occidentalis* | Hocc | A | [hr-01](#hr-01) | yes |  | yes |
| *Hanseniaspora opuntiae* | Hopu | A | [w-04](#w-04) |  | yes |  |
| *Hanseniaspora osmophila* | Hosm | A | [w-07](#w-07) |  | yes |  |
| *Hanseniaspora uvarum* | Huva | A | [w-01](#w-01) |  | yes |  |
| *Hanseniaspora valbyensis* | Hval | A | [w-06](#w-06) |  | yes |  |
| *Hanseniaspora vineae* | Hvin | A | [w-08](#w-08) |  | yes |  |
| *Hericium erinaceus* | Heri | A | [w-47](#w-47) |  | yes |  |
| *Histoplasma capsulatum* | Hcap | A | [wr-10](#wr-10) |  | yes | yes |
| *Histoplasma ohiense* | Hohi | A | [w-44](#w-44) |  | yes |  |
| *Hortaea werneckii* | Hwer | A | [w-52](#w-52) |  | yes |  |
| *Hyalorbilia sp. Y1-2026* | HyalSpY12026 | A+B | [w-57](#w-57) |  | yes |  |
| *Hyalorbilia sp. Y10-2026* | HyalSpY102026 | A+B | [w-62](#w-62) |  | yes |  |
| *Hyalorbilia sp. Y11-2026* | HyalSpY112026 | A+B | [w-61](#w-61) |  | yes |  |
| *Hyalorbilia sp. Y12-2026* | HyalSpY122026 | A+B | [w-55](#w-55) |  | yes |  |
| *Hyalorbilia sp. Y13-2026* | HyalSpY132026 | A+B | [w-60](#w-60) |  | yes |  |
| *Hyalorbilia sp. Y14-2026* | HyalSpY142026 | A+B | [w-59](#w-59) |  | yes |  |
| *Hyalorbilia sp. Y2-2026* | HyalSpY22026 | A+B | [w-58](#w-58) |  | yes |  |
| *Hyalorbilia sp. Y3-2026* | HyalSpY32026 | A+B | [w-53](#w-53) |  | yes |  |
| *Hyalorbilia sp. Y4-2026* | HyalSpY42026 | A+B | [w-54](#w-54) |  | yes |  |
| *Hyalorbilia sp. Y5-2026* | HyalSpY52026 | A+B | [w-66](#w-66) |  | yes |  |
| *Hyalorbilia sp. Y6-2026* | HyalSpY62026 | A+B | [w-63](#w-63) |  | yes |  |
| *Hyalorbilia sp. Y7-2026* | HyalSpY72026 | A+B | [w-65](#w-65) |  | yes |  |
| *Hyalorbilia sp. Y8-2026* | HyalSpY82026 | A+B | [w-64](#w-64) |  | yes |  |
| *Hyalorbilia sp. Y9-2026* | HyalSpY92026 | A+B | [w-56](#w-56) |  | yes |  |
| *Hyphopichia burtonii* | Hbur | A | [w-10](#w-10) |  | yes |  |
| *Hypomyces semicircularis* | Hsem | A | [w-44](#w-44) |  | yes |  |
| *Hypoxylon guilanense* | Hygui | A+B | [w-47](#w-47) |  | yes |  |
| *Hypoxylon invadens* | Hinv | A+B | [w-46](#w-46) |  | yes |  |
| *Hypoxylon texense* | Htex | A | [w-50](#w-50) |  | yes |  |
| *Insectozyma corydali* | Icor | A | [w-07](#w-07) |  | yes |  |
| *Insectozyma verbasci* | Iver | A | [w-08](#w-08) |  | yes |  |
| *Isaria sinclairii* | Isin | A | [w-21](#w-21) |  | yes |  |
| *Jaminaea angkorensis* | Jang | A | [wr-07](#wr-07) |  | yes | yes |
| *Jaminaea pallidilutea* | Jpal | A | [wr-06](#wr-06) |  | yes | yes |
| *Kalmusia sp. IMI 367209* | KalmSpIMI36720 | A | [w-47](#w-47) |  | yes |  |
| *Kluyveromyces marxianus* | Kmar | A | [w-05](#w-05) |  | yes |  |
| *Komagataea qinlingensis* | Kqin | A | [w-09](#w-09) |  | yes |  |
| *Komagataella pastoris* | Kpas | A | [w-02](#w-02) |  | yes |  |
| *Komagataella phaffii* | Kpha | A | [wr-01](#wr-01) |  | yes | yes |
| *Kregervanrija delftensis* | Kdel | A | [w-10](#w-10) |  | yes |  |
| *Kregervanrija fluxuum* | Kflu | A | [w-11](#w-11) |  | yes |  |
| *Kuraishia capsulata* | Kcap | A | [w-07](#w-07) |  | yes |  |
| *Kwoniella bestiolae* | Kbes | A | [w-29](#w-29) |  | yes |  |
| *Kwoniella botswanensis* | Kbot | A | [w-32](#w-32) |  | yes |  |
| *Kwoniella dejecticola* | Kdej | A | [w-30](#w-30) |  | yes |  |
| *Kwoniella endophytica* | Kend | A+B | [w-24](#w-24) |  | yes |  |
| *Kwoniella europaea* | Keur | A | [hw-01](#hw-01) | yes | yes |  |
| *Kwoniella fici* | Kfic | A | [w-21](#w-21) |  | yes |  |
| *Kwoniella mangrovensis* | Kman | A | [hw-03](#hw-03) | yes | yes |  |
| *Kwoniella newhampshirensis* | Knew | A | [w-18](#w-18) |  | yes |  |
| *Kwoniella ovata* | Kova | A | [w-28](#w-28) |  | yes |  |
| *Kwoniella pini* | Kpin | A | [w-20](#w-20) |  | yes |  |
| *Kwoniella shandongensis* | Ksha | A | [w-25](#w-25) |  | yes |  |
| *Kwoniella shivajii* | Kshi | A | [w-22](#w-22) |  | yes |  |
| *Kwoniella sp. B9012* | KwonSpB9012 | A | [w-31](#w-31) |  | yes |  |
| *Kwoniella sp. CBS 6097* | KwonSpCBS6097 | A | [w-26](#w-26) |  | yes |  |
| *Kwoniella sp. CBS 9459* | KwonSpCBS9459 | A | [w-27](#w-27) |  | yes |  |
| *Kwoniella sp. DSM 103209* | KwonSpDSM10320 | A+B | [w-34](#w-34) |  | yes |  |
| *Kwoniella sp. DSM 27419* | KwonSpDSM27419 | A | [w-15](#w-15) |  | yes |  |
| *Kwoniella sp. JL210* | KwonSpJL210 | A+B | [w-23](#w-23) |  | yes |  |
| *Kwoniella sp. JL263* | KwonSpJL263 | A+B | [w-33](#w-33) |  | yes |  |
| *Laburnicola sp. R22_1* | LabuSpR221 | A | [w-60](#w-60) |  | yes |  |
| *Lachancea nothofagi* | Lnot | A | [w-07](#w-07) |  | yes |  |
| *Lachancea thermotolerans* | Lathe | A | [w-05](#w-05) |  | yes |  |
| *Laricifomes officinalis* | Loff | A | [w-26](#w-26) |  | yes |  |
| *Leotiomycetes sp. Styx10C10m-37* | LeotSpStyx10C1 | A | [w-24](#w-24) |  | yes |  |
| *Lepraria finkii* | Lfin | A | [wr-13](#wr-13) |  | yes | yes |
| *Liangdongia quercuum* | Lque | A | [h-01](#h-01) | yes |  |  |
| *Lipomyces maratuensis* | Lmar | A+B | [w-15](#w-15) |  | yes |  |
| *Lizanozyma spartinae* | Lspa | A | [w-08](#w-08) |  | yes |  |
| *Lodderomyces beijingensis* | Lbei | A | [wr-04](#wr-04) |  | yes | yes |
| *Lodderomyces parapsilosis* | Lpar | A | [wr-02](#wr-02) |  | yes | yes |
| *Lodderomyces theae* | Lthe | A | [w-11](#w-11) |  | yes |  |
| *Lomentospora prolificans* | Lpro | A | [w-41](#w-41) |  | yes |  |
| *Macrocybe indica* | Mind | A | [wr-10](#wr-10) |  | yes | yes |
| *Macrophomina phaseolina* | Mpha | A | [w-53](#w-53) |  | yes |  |
| *Madurella fahalii* | Mfah | A | [w-45](#w-45) |  | yes |  |
| *Madurella pseudomycetomatis (nom. inval.)* | Mpse | A | [w-38](#w-38) |  | yes |  |
| *Magnusiomyces capitatus* | Mcap | A | [wr-05](#wr-05) |  | yes | yes |
| *Magnusiomyces clavatus* | Mcla | A | [w-14](#w-14) |  | yes |  |
| *Magnusiomyces fungicola* | Mfun | A | [wr-06](#wr-06) |  | yes | yes |
| *Magnusiomyces paraingens* | Mpar | A | [w-19](#w-19) |  | yes |  |
| *Magnusiomyces suaveolens* | Msua | A | [wr-07](#wr-07) |  | yes | yes |
| *Malassezia arunalokei* | Maru | A | [w-05](#w-05) |  | yes |  |
| *Malassezia brasiliensis* | Mbra | A | [w-04](#w-04) |  | yes |  |
| *Malassezia equina* | Mequ | A | [w-02](#w-02) |  | yes |  |
| *Malassezia psittaci* | Mpsi | A | [w-01](#w-01) |  | yes |  |
| *Malassezia sp. CBS 17886* | MalaSpCBS17886 | A | [w-03](#w-03) |  | yes |  |
| *Marasmius oreades* | More | A | [w-49](#w-49) |  | yes |  |
| *Marasmius tenuissimus* | Mten | A | [w-59](#w-59) |  | yes |  |
| *Marquandomyces marquandii* | Mmar | A | [w-48](#w-48) |  | yes |  |
| *Martiniozyma asiatica (nom. inval.)* | Masi | A | [wr-01](#wr-01) |  | yes | yes |
| *Massospora cicadina* | Mcic | A | [host-w-04](#host-w-04) |  | yes |  |
| *Maudiozyma humilis* | Mhum | A | [wr-04](#wr-04) |  | yes | yes |
| *Metapochonia suchlasporia* | Msuc | A+B | [w-46](#w-46) |  | yes |  |
| *Metarhizium brunneum* | Mbru | A | [w-42](#w-42) |  | yes |  |
| *Metarhizium robertsii* | Mrob | A | [w-48](#w-48) |  | yes |  |
| *Metschnikowia sp. JCM 33374* | MetsSpJCM33374 | A | [w-17](#w-17) |  | yes |  |
| *Metschnikowia sp. NBRC 115071* | MetsSpNBRC1150 | A+B | [wr-05](#wr-05) |  | yes | yes |
| *Metschnikowia sp. NBRC 115074* | MetscSpNBRC1150 | A+B | [w-14](#w-14) |  | yes |  |
| *Metschnikowia sp. NBRC 115076* | MetscSpNBRC11502 | A+B | [wr-06](#wr-06) |  | yes | yes |
| *Meyerozyma caribbica* | Mcar | A | [w-03](#w-03) |  | yes |  |
| *Microbotryomycetes sp. JL201* | MicrSpJL201 | A | [w-15](#w-15) |  | yes |  |
| *Microbotryomycetes sp. JL221* | MicrSpJL221 | A | [w-18](#w-18) |  | yes |  |
| *Microbotryum scorzonerae* | Msco | A | [w-24](#w-24) |  | yes |  |
| *Microdochium majus* | Mmaj | A | [w-40](#w-40) |  | yes |  |
| *Microdochium nivale* | Mniv | A | [w-41](#w-41) |  | yes |  |
| *Moesziomyces antarcticus* | Mant | A | [w-15](#w-15) |  | yes |  |
| *Monosporozyma servazzii* | Mser | A | [wr-02](#wr-02) |  | yes | yes |
| *Monosporozyma unispora* | Muni | A | [wr-03](#wr-03) |  | yes | yes |
| *Morchella eximia* | Mexi | A | [w-53](#w-53) |  | yes |  |
| *Morchella rufobrunnea* | Mruf | A | [hw-02](#hw-02) | yes | yes |  |
| *Morchella sextelata* | Msex | A | [hw-03](#hw-03) | yes | yes |  |
| *Morchella sp. 2014-9hei* | MorcSp20149hei | A | [w-62](#w-62) |  | yes |  |
| *Morchella sp. 2015-Win8* | MorcSp2015Win8 | A | [w-59](#w-59) |  | yes |  |
| *Morchella sp. 2015-shanyang* | MorcSp2015shan | A | [w-56](#w-56) |  | yes |  |
| *Morchella sp. 2016-103* | MorcSp2016103 | A | [w-54](#w-54) |  | yes |  |
| *Morchella sp. 2016-41* | MorcSp201641 | A | [w-58](#w-58) |  | yes |  |
| *Morchella sp. 2016-50* | MorcSp201650 | A | [w-64](#w-64) |  | yes |  |
| *Morchella sp. 2016-57* | MorcSp201657 | A | [w-55](#w-55) |  | yes |  |
| *Morchella sp. 2016-72* | MorcSp201672 | A | [w-61](#w-61) |  | yes |  |
| *Morchella sp. 2018-W16* | MorcSp2018W16 | A | [w-66](#w-66) |  | yes |  |
| *Morchella sp. 2018-W22B* | MorcSp2018W22B | A | [w-57](#w-57) |  | yes |  |
| *Morchella sp. 2018-W26* | MorcSp2018W26 | A | [w-60](#w-60) |  | yes |  |
| *Morchella sp. 2018-W30* | MorcSp2018W30 | A | [hw-01](#hw-01) | yes | yes |  |
| *Morchella sp. 2018-W38C* | MorcSp2018W38C | A | [w-65](#w-65) |  | yes |  |
| *Morchella sp. 2018-W45* | MorcSp2018W45 | A | [w-63](#w-63) |  | yes |  |
| *Mortierella sp. BG05-04* | MortSpBG0504 | B | [wr-13](#wr-13) |  | yes | yes |
| *Mortierella sp. BG05-11* | MortSpBG0511 | B | [wr-12](#wr-12) |  | yes | yes |
| *Mortierella sp. NG01-01* | MortSpNG0101 | B | [wr-10](#wr-10) |  | yes | yes |
| *Mortierella sp. NG01-10* | MortSpNG0110 | B | [wr-11](#wr-11) |  | yes | yes |
| *Mortierella sp. NG01-12* | MortSpNG0112 | B | [wr-16](#wr-16) |  | yes | yes |
| *Mortierella sp. SJ01-01* | MortSpSJ0101 | B | [wr-15](#wr-15) |  | yes | yes |
| *Mortierella sp. SJ01-07* | MortSpSJ0107 | B | [wr-14](#wr-14) |  | yes | yes |
| *Mrakia gelida* | Mgel | A | [w-34](#w-34) |  | yes |  |
| *Mrakia robertii* | Mrrob | A | [w-26](#w-26) |  | yes |  |
| *Mucor circinelloides* | Mcir | A | [wr-09](#wr-09) |  | yes | yes |
| *Mycogone sp.* | MycoSpx | A | [w-39](#w-39) |  | yes |  |
| *Myriodontium keratinophilum* | Mker | A | [w-23](#w-23) |  | yes |  |
| *Myriosclerotinia sulcatula* | Msul | A | [wr-15](#wr-15) |  | yes | yes |
| *Naematelia aurantialba* | Naur | A | [w-18](#w-18) |  | yes |  |
| *Naganishia adeliensis* | Nade | A | [w-20](#w-20) |  | yes |  |
| *Naganishia albida* | Nalb | A | [w-19](#w-19) |  | yes |  |
| *Naganishia liquefaciens* | Nliq | A | [w-17](#w-17) |  | yes |  |
| *Nakaseomyces bracarensis* | Nbra | A | [w-09](#w-09) |  | yes |  |
| *Nakaseomyces glabratus* | Ngla | A | [w-10](#w-10) |  | yes |  |
| *Nannizziopsis barbatae* | Nbar | A | [w-28](#w-28) |  | yes |  |
| *Neocucurbitaria cava* | Ncav | A | [w-36](#w-36) |  | yes |  |
| *Neonectria faginata* | Nfag | A | [w-47](#w-47) |  | yes |  |
| *Niebla homalea* | Nhom | A | [w-54](#w-54) |  | yes |  |
| *Nothophaeocryptopus gaeumannii* | Ngae | A | [w-39](#w-39) |  | yes |  |
| *Ogataea polymorpha* | Opol | A | [w-01](#w-01) |  | yes |  |
| *Onygena corvina* | Ocor | A | [wr-07](#wr-07) |  | yes | yes |
| *Ophiocordyceps camponoti-floridani* | Ocam | A | [w-27](#w-27) |  | yes |  |
| *Paracoccidioides brasiliensis* | Pbra | A | [w-27](#w-27) |  | yes |  |
| *Paragyromitra xinjiangensis* | Pxin | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Parahypoxylon ruwenzoriense* | Pruw | A | [w-53](#w-53) |  | yes |  |
| *Parajaminaea phylloscopi* | Pphy | A | [wr-05](#wr-05) |  | yes | yes |
| *Parametarhizium changbaiense* | Pcha | A | [w-24](#w-24) |  | yes |  |
| *Paramyrothecium sp. XJ0827* | ParaSpXJ0827 | A | [w-55](#w-55) |  | yes |  |
| *Peltaster fructicola* | Pfru | A | [w-16](#w-16) |  | yes |  |
| *Penicillium daleae* | Pdal | A | [w-45](#w-45) |  | yes |  |
| *Penicillium discolor* | Pdis | A | [wr-09](#wr-09) |  | yes | yes |
| *Penicillium expansum* | Pexp | A | [w-31](#w-31) |  | yes |  |
| *Penicillium rubens* | Prub | A | [w-30](#w-30) |  | yes |  |
| *Penicillium sclerotiorum* | Pscl | A | [w-35](#w-35) |  | yes |  |
| *Penicillium sp. D9* | PeniSpD9 | A | [w-36](#w-36) |  | yes |  |
| *Penicillium sp. F2(2024)* | PeniSpF22024 | A | [w-34](#w-34) |  | yes |  |
| *Penicillium sp. F50* | PeniSpF50 | A | [w-32](#w-32) |  | yes |  |
| *Penicillium sp. F51* | PeniSpF51 | A | [w-33](#w-33) |  | yes |  |
| *Penicillium viticola* | Pvit | A+B | [wr-10](#wr-10) |  | yes | yes |
| *Peroneutypa scoparia* | Psco | A | [w-51](#w-51) |  | yes |  |
| *Peroneutypa sp. 2 Styx25C100m-44* | PeroSp2Styx25C | A | [w-52](#w-52) |  | yes |  |
| *Petasospora fabianii* | Pfab | A | [w-09](#w-09) |  | yes |  |
| *Petasospora sylvatica* | Psyl | A | [w-12](#w-12) |  | yes |  |
| *Pezicula rhizophila* | Prhi | A | [w-63](#w-63) |  | yes |  |
| *Phaffomycetaceae sp. UCD2329* | PhafSpUCD2329 | A | [w-10](#w-10) |  | yes |  |
| *Phialemonium thermophilum* | Pthe | A | [w-26](#w-26) |  | yes |  |
| *Phlyctema vagabunda* | Pvag | A | [wr-12](#wr-12) |  | yes | yes |
| *Phomopsis mahothocarpi* | Pmah | A | [w-62](#w-62) |  | yes |  |
| *Phyllachora maydis* | Pmay | A | [wr-16](#wr-16) |  | yes | yes |
| *Pichia kluyveri* | Pklu | A | [wr-02](#wr-02) |  | yes | yes |
| *Pichia kudriavzevii* | Pkud | A | [w-04](#w-04) |  | yes |  |
| *Pichia manshurica* | Pman | A | [w-07](#w-07) |  | yes |  |
| *Pichia occidentalis* | Pocc | A | [w-08](#w-08) |  | yes |  |
| *Pithoascus sp. SM-2023a* | PithSpSM2023a | A | [wr-09](#wr-09) |  | yes | yes |
| *Plenodomus biglobosus* | Pbig | A | [wr-10](#wr-10) |  | yes | yes |
| *Plenodomus lindquistii* | Plin | A | [wr-12](#wr-12) |  | yes | yes |
| *Plenodomus lingam* | Pllin | A | [wr-11](#wr-11) |  | yes | yes |
| *Pneumocystis sp. 'macacae'* | PneuSpmacacae | A | [host-wr-01](#host-wr-01) |  | yes | yes |
| *Podosphaera xanthii* | Pxan | A | [big-w-01](#big-w-01) |  | yes |  |
| *Podospora anserina* | Pans | A | [w-39](#w-39) |  | yes |  |
| *Podospora bellae-mahoneyi* | Pbel | A | [w-35](#w-35) |  | yes |  |
| *Podospora comata* | Pcom | A | [w-36](#w-36) |  | yes |  |
| *Podospora pauciseta* | Ppau | A+B | [w-30](#w-30) |  | yes |  |
| *Podospora pseudoanserina* | Ppse | A | [w-38](#w-38) |  | yes |  |
| *Podospora pseudocomata* | Popse | A | [w-37](#w-37) |  | yes |  |
| *Podospora pseudopauciseta* | Podpseu | A | [w-40](#w-40) |  | yes |  |
| *Podospora tetraspora* | Ptet | A | [w-29](#w-29) |  | yes |  |
| *Polyrhizophydium stewartii* | Pste | A | [w-28](#w-28) |  | yes |  |
| *Pseudogymnoascus destructans* | Pdes | A | [w-37](#w-37) |  | yes |  |
| *Pseudogymnoascus sp. Gd267* | PseuSpGd267 | A+B | [w-30](#w-30) |  | yes |  |
| *Pseudopithomyces sp.* | PseuSpx | A+B | [w-43](#w-43) |  | yes |  |
| *Psilocybe allenii* | Pall | A | [w-65](#w-65) |  | yes |  |
| *Psilocybe azurescens* | Pazu | A | [w-64](#w-64) |  | yes |  |
| *Psilocybe caeruleorhiza* | Pcae | A | [w-61](#w-61) |  | yes |  |
| *Psilocybe cyanescens* | Pcya | A | [w-51](#w-51) |  | yes |  |
| *Psilocybe maluti* | Pmal | A | [w-52](#w-52) |  | yes |  |
| *Psilocybe semilanceata* | Psem | A | [w-43](#w-43) |  | yes |  |
| *Psilocybe zapotecorum* | Pzap | A | [w-62](#w-62) |  | yes |  |
| *Puccinia graminis* | Pgra | A | [big-hwr-02](#big-hwr-02) | yes | yes | yes |
| *Puccinia hordei* | Phor | A | [big-h-01](#big-h-01) | yes |  |  |
| *Puccinia striiformis* | Pstr | A | [hwr-01](#hwr-01) | yes | yes | yes |
| *Puccinia triticina* | Ptri | A | [big-hwr-01](#big-hwr-01) | yes | yes | yes |
| *Pulveroboletus ravenelii* | Prav | A | [w-54](#w-54) |  | yes |  |
| *Purpureocillium takamizusanense* | Ptak | A | [w-38](#w-38) |  | yes |  |
| *Pyricularia grisea* | Pgri | A | [w-49](#w-49) |  | yes |  |
| *Pyricularia oryzae* | Pory | A | [wr-14](#wr-14) |  | yes | yes |
| *Rhexocercosporidium sp.* | RhexSpx | A+B | [w-66](#w-66) |  | yes |  |
| *Rhizoctonia solani* | Rsol | A | [w-46](#w-46) |  | yes |  |
| *Rhizophagus irregularis* | Rirr | A | [big-hr-01](#big-hr-01) | yes |  | yes |
| *Rhizopus arrhizus* | Rarr | A | [w-48](#w-48) |  | yes |  |
| *Rhizopus microsporus* | Rmic | A | [w-25](#w-25) |  | yes |  |
| *Rhodotorula araucariae* | Rara | A | [w-17](#w-17) |  | yes |  |
| *Rhodotorula dairenensis* | Rdai | A | [w-16](#w-16) |  | yes |  |
| *Rhodotorula diobovata* | Rdio | A | [w-23](#w-23) |  | yes |  |
| *Rhodotorula evergladensis* | Reve | A+B | [w-18](#w-18) |  | yes |  |
| *Rhodotorula graminis* | Rgra | A | [w-21](#w-21) |  | yes |  |
| *Rhodotorula kratochvilovae* | Rkra | A | [w-24](#w-24) |  | yes |  |
| *Rhodotorula mucilaginosa* | Rmuc | A | [w-22](#w-22) |  | yes |  |
| *Rhodotorula pacifica* | Rpac | A | [w-20](#w-20) |  | yes |  |
| *Rhodotorula paludigena* | Rpal | A | [w-25](#w-25) |  | yes |  |
| *Rhodotorula sphaerocarpa* | Rsph | A | [w-14](#w-14) |  | yes |  |
| *Rhodotorula toruloides* | Rtor | A | [w-19](#w-19) |  | yes |  |
| *Saccharomyces eubayanus* | Seub | A | [wr-02](#wr-02) |  | yes | yes |
| *Saccharomyces kudriavzevii* | Skud | A | [wr-04](#wr-04) |  | yes | yes |
| *Saccharomyces paradoxus* | Spar | A | [wr-03](#wr-03) |  | yes | yes |
| *Saccharomycodes ludwigii* | Slud | A | [w-10](#w-10) |  | yes |  |
| *Saccharomycodes sp. B7079-1* | SaccSpB70791 | A | [w-12](#w-12) |  | yes |  |
| *Saccharomycopsis crataegensis* | Scra | A | [wr-04](#wr-04) |  | yes | yes |
| *Sarcodon imbricatus* | Simb | A+B | [hw-01](#hw-01) | yes | yes |  |
| *Scedosporium apiospermum* | Sapi | A | [w-48](#w-48) |  | yes |  |
| *Scedosporium aurantiacum* | Saur | A | [w-45](#w-45) |  | yes |  |
| *Scheffersomyces stipitis* | Ssti | A | [wr-04](#wr-04) |  | yes | yes |
| *Schizosaccharomyces japonicus* | Sjap | A | [wr-03](#wr-03) |  | yes | yes |
| *Schizosaccharomyces versatilis (nom. inval.)* | Sver | A | [w-14](#w-14) |  | yes |  |
| *Schizothecium sp. GE-2024c* | SchiSpGE2024c | A | [w-29](#w-29) |  | yes |  |
| *Schizothecium sp. GE-2024d* | SchiSpGE2024d | A | [w-33](#w-33) |  | yes |  |
| *Schizothecium sp. GE-2024f* | SchiSpGE2024f | A | [w-30](#w-30) |  | yes |  |
| *Schizothecium sp. GE-2024q* | SchiSpGE2024q | A | [w-41](#w-41) |  | yes |  |
| *Schizothecium sp. PSN970A-sp2* | SchiSpPSN970As | A | [w-38](#w-38) |  | yes |  |
| *Schwanniomyces capriottii* | Scap | A | [w-08](#w-08) |  | yes |  |
| *Sorochytrium milnesiophthora* | Smil | A | [w-23](#w-23) |  | yes |  |
| *Sparassis latifolia* | Slat | A | [hr-02](#hr-02) | yes |  | yes |
| *Sphaerulina musiva* | Smus | A | [wr-08](#wr-08) |  | yes | yes |
| *Sporobolomyces pararoseus* | Sppar | A | [wr-07](#wr-07) |  | yes | yes |
| *Sporobolomyces roseus* | Sros | A | [wr-08](#wr-08) |  | yes | yes |
| *Starmerella bacillaris* | Sbac | A | [wr-01](#wr-01) |  | yes | yes |
| *Stereocaulon virgatum* | Svir | A | [wr-11](#wr-11) |  | yes | yes |
| *Stereum hirsutum* | Shir | A | [w-58](#w-58) |  | yes |  |
| *Stropharia rugosoannulata* | Srug | A | [w-52](#w-52) |  | yes |  |
| *Sympodiomycopsis kandeliae* | Skan | A | [wr-05](#wr-05) |  | yes | yes |
| *Taiozyma onychis* | Tony | A | [w-09](#w-09) |  | yes |  |
| *Talaromyces marneffei* | Tmar | A | [w-25](#w-25) |  | yes |  |
| *Talaromyces sp. F31* | TalaSpF31 | A | [w-35](#w-35) |  | yes |  |
| *Tardiomyces blankii* | Tbla | A | [w-13](#w-13) |  | yes |  |
| *Teunia sp.* | TeunSpx | A+B | [w-19](#w-19) |  | yes |  |
| *Thelonectria discophora* | Tdis | A | [w-44](#w-44) |  | yes |  |
| *Torulaspora delbrueckii* | Tdel | A | [w-01](#w-01) |  | yes |  |
| *Torulaspora globosa* | Tglo | A | [w-02](#w-02) |  | yes |  |
| *Torulaspora quercuum* | Tque | A | [w-04](#w-04) |  | yes |  |
| *Trichoderma afroharzianum* | Tafr | A | [w-46](#w-46) |  | yes |  |
| *Trichoderma capillare* | Tcap | B | [w-42](#w-42) |  | yes |  |
| *Trichoderma cornu-damae* | Tcor | A | [hw-02](#hw-02) | yes | yes |  |
| *Trichoderma gamsii* | Tgam | A | [w-43](#w-43) |  | yes |  |
| *Trichoderma reesei* | Tree | A | [w-35](#w-35) |  | yes |  |
| *Trichoderma simmonsii* | Tsim | A | [wr-13](#wr-13) |  | yes | yes |
| *Umbelopsis sp. WA50703* | UmbeSpWA50703 | A | [w-22](#w-22) |  | yes |  |
| *Vairimorpha bombi* | Vbom | A | [host-w-02](#host-w-02) |  | yes |  |
| *Vanrija albida* | Valb | A | [w-22](#w-22) |  | yes |  |
| *Venturia effusa* | Veff | A | [w-50](#w-50) |  | yes |  |
| *Venturiaceae sp. KMAF11* | VentSpKMAF11 | A | [w-49](#w-49) |  | yes |  |
| *Verpa bohemica* | Vboh | A | [hr-01](#hr-01) | yes |  | yes |
| *Verpa conica* | Vcon | A | [hr-02](#hr-02) | yes |  | yes |
| *Verticillium dahliae* | Vdah | A | [w-36](#w-36) |  | yes |  |
| *Victoriomyces sp. MUT 5898* | VictSpMUT5898 | A+B | [w-32](#w-32) |  | yes |  |
| *Victoriomyces sp. MUT 5937* | VictSpMUT5937 | A+B | [w-33](#w-33) |  | yes |  |
| *Vishniacozyma carnescens* | Vcar | B | [w-16](#w-16) |  | yes |  |
| *Wallemia ichthyophaga* | Wich | A | [w-01](#w-01) |  | yes |  |
| *Wallemia mellicola* | Wmel | A | [w-02](#w-02) |  | yes |  |
| *Waltiozyma solani* | Wsol | A | [w-11](#w-11) |  | yes |  |
| *Wickerhamomyces canadensis* | Wcan | A | [h-01](#h-01) | yes |  |  |
| *Williopsis vartiovaarae* | Wvar | A | [w-06](#w-06) |  | yes |  |
| *Yamadazyma jaroonii* | Yjar | A | [w-04](#w-04) |  | yes |  |
| *Yarrowia lipolytica* | Ylip | A | [wr-06](#wr-06) |  | yes | yes |
| *Zancudomyces culisetae* | Zcul | A | [wr-08](#wr-08) |  | yes | yes |
| *Zygosaccharomyces rouxii* | Zrou | A | [w-03](#w-03) |  | yes |  |
| *Zygotorulaspora florentina* | Zflo | A | [w-05](#w-05) |  | yes |  |
| *Zymoseptoria tritici* | Ztri | A | [w-45](#w-45) |  | yes |  |
| *[Candida] anglica* | Cang | A | [w-13](#w-13) |  | yes |  |
| *fungal sp. IPV F-433* | FungSpIPVF433 | A | [w-34](#w-34) |  | yes |  |

## The species, pool by pool

Each run's relation to the isolate: *same BioSample*; *same study, same strain*;
*same strain, another study*; or **another strain** (group B only). The papers
are the ones that report the run's study: its BioProject's own publication, or
the paper that cites its accessions; numbers refer to the
[references](#references).

### hwr-01

Hi-C, WGS and RNA-seq; 6 species of 41.5 to 89.5 Mb; 49.8 GB to download. Hi-C libraries: hic-dpnii,hic-none.

**Ccer**: *Ceratobasidium cereale* (Agaricomycetes; group A). Isolate R0301, SAMN18477932. Genome 41.5 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 18.39 Gb (443x, mean read 28.3 kb), chemistry `r9`, median read Q8.0:
  SRR14075383 (PromethION, 2024; same BioSample) in PRJNA717151: [1] (published 2020, before the runs' release in 2024); also cited by [2]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 13.6% of reads, GATCANTC 1.1%):
  SRR14075384 (HiSeq X Ten, 59.4M pairs in all; same BioSample) in PRJNA717151: [1] (published 2020, before the runs' release in 2024); also cited by [2]
- WGS:
  SRR14075380 (HiSeq X Ten, 204.5M pairs in all; same BioSample) in PRJNA717151: [1] (published 2020, before the runs' release in 2024); also cited by [2]
- RNA-seq:
  SRR27558496, SRR27558497 (Illumina NovaSeq 6000, 92.8M pairs in all; same strain, another study) in PRJNA1063871: [3]
- Compare with GCA_049000075.1 (Complete Genome, strain=R0301; the same strain).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).

**Cfru**: *Colletotrichum fructicola* (Sordariomycetes; group A). Isolate 1104-7, SAMN06348201. Genome 56.6 Mb (median of assemblies), 12 chromosomes; genetic code 1.

- Nanopore, 7.56 Gb (133x, mean read 20.6 kb), chemistry `r9`, median read Q4.5:
  SRR10423968 (PromethION, 2020; same BioSample) in PRJNA588516: [4], [5]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 48.2% of reads, GATCANTC 1.0%):
  SRR10416202 (Illumina HiSeq 2500, 77.3M pairs in all; same BioSample) in PRJNA588303: [6], [7]; also cited by [8], [9], [5]
- WGS:
  SRR25457082 (Illumina HiSeq 2000, 29.7M pairs in all; same BioSample) in PRJNA999379: [5]
- RNA-seq:
  SRR29232467, SRR29232468 (HiSeq X Ten, 65.4M pairs in all; same BioSample) in PRJNA1110392: [5], [10]
- Compare with GCA_002314275.2 (Scaffold, strain=1104-7; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).

**Foxy**: *Fusarium oxysporum* (Sordariomycetes; group A). Isolate JCP043, SAMN40919072. Genome 50.4 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 111.54 Gb (2215x, mean read 20.5 kb), chemistry `NA`, median read Q14.8:
  SRR35856527 (PromethION, 2026; same BioSample) in PRJNA1098703: [11]; also cited by [12]
- Hi-C, enzymes `none` (no junction of a known enzyme; GATCGATC in 0.2% of reads, GATCANTC 0.9%; 80% of mapped pairs far apart or on two sequences):
  SRR35856519 (Illumina HiSeq X, 21.2M pairs in all; same BioSample) in PRJNA1098703: [11]; also cited by [12]
- WGS:
  SRR28734937 (Illumina HiSeq 4000, 16.4M pairs in all; same BioSample) in PRJNA1098703: [11]; also cited by [12]
- RNA-seq:
  SRR35856514, SRR35856515 (Element AVITI, 107.1M pairs in all; same BioSample) in PRJNA1098703: [11]; also cited by [12]
- Compare with GCA_055944325.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Gesc**: *Gyromitra esculenta* (Pezizomycetes; group A). Isolate 21701, SAMN40859938. Genome 47.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.61 Gb (119x, mean read 7.2 kb), chemistry `r9`, median read Q12.8:
  SRR28618651 (PromethION, 2024; same BioSample) in PRJNA1096980: [13]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 55.8% of reads, GATCANTC 1.4%):
  SRR28618650 (DNBSEQ-G400, 222.3M pairs in all; same BioSample) in PRJNA1096980: [13]
- WGS:
  SRR28618654 (DNBSEQ-G400, 19.7M pairs in all; same BioSample) in PRJNA1096980: [13]
- RNA-seq:
  SRR28618652 (DNBSEQ-G400, 13.7M pairs in all; same BioSample) in PRJNA1096980: [13]
- Compare with GCA_038503075.1 (Scaffold, strain=21701; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Pstr**: *Puccinia striiformis* (Pucciniomycetes; group A). Isolate 134E16A+17+33+, SAMN20585433. Genome 89.5 Mb, 18 chromosomes, ploidy 2; genetic code 1.

- Nanopore, 5.69 Gb (64x, mean read 20.2 kb), chemistry `r9`, median read Q13.7:
  SRR15357739 (MinION, 2021; same BioSample) in PRJNA749614: [14], [15]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 6.5% of reads, GATCANTC 1.2%):
  SRR15357737 (NextSeq 2000, 110.9M pairs in all; same BioSample) in PRJNA749614: [14], [15]
- WGS:
  SRR15357740 (NextSeq 2000, 23.1M pairs in all; same BioSample) in PRJNA749614: [14], [15]
- RNA-seq:
  SRR15357733, SRR15357734 (Illumina NovaSeq 6000, 148.1M pairs in all; same BioSample) in PRJNA749614: [14], [15]
- Compare with GCA_021901695.1 (Chromosome, strain=134E16A+17+33+; the reads' own BioSample).
- BUSCO `pucciniomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: dikaryotic: its two nuclei's haplotypes both assemble (ploidy 2).

**Pxin**: *Paragyromitra xinjiangensis* (Pezizomycetes; group A). Isolate 21138, SAMN40859939. Genome 48.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.12 Gb (168x, mean read 5.4 kb), chemistry `r9`, median read Q10.7:
  SRR28618646 (PromethION, 2024; same BioSample) in PRJNA1096980: [13]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 51.7% of reads, GATCANTC 1.5%):
  SRR28618645 (Illumina HiSeq 4000, 177.6M pairs in all; same BioSample) in PRJNA1096980: [13]
- WGS:
  SRR28618648 (DNBSEQ-G400, 14.9M pairs in all; same BioSample) in PRJNA1096980: [13]
- RNA-seq:
  SRR28618647 (DNBSEQ-G400, 24.0M pairs in all; same BioSample) in PRJNA1096980: [13]
- Compare with GCA_038503065.1 (Contig, strain=21138; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### hw-01

Hi-C and WGS; 3 species of 22.8 to 52 Mb; 11.9 GB to download. Hi-C libraries: hic-dpnii,hic-msei.

**Keur**: *Kwoniella europaea* (Tremellomycetes; group A). Isolate PYCC6329, SAMN02412473. Genome 22.8 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 1.55 Gb (68x, mean read 4.2 kb), chemistry `r9`, median read Q11.4:
  SRR7167094 (MinION, 2019; same BioSample) in PRJNA227932: [16]
- Hi-C, enzymes `MseI` (TTATAA junctions in 17% of reads (2.1x a shuffled motif); GATCGATC in 0.5% of reads, GATCANTC 1.4%; 24% of mapped pairs far apart or on two sequences):
  SRR27480685 (Illumina HiSeq 2500, 0.4M pairs in all; same BioSample) in PRJNA1063268: [16]
- WGS:
  SRR1062986 (Illumina HiSeq 2000, 89.2M pairs in all; same BioSample) in PRJNA227932: [16]
- Compare with GCA_036810445.1 (Complete Genome, strain=PYCC6329; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**MorcSp2018W30**: *Morchella sp. 2018-W30* (Pezizomycetes; group A). Isolate 2018-W30, SAMN15053164. Genome 52.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.84 Gb (151x, mean read 20.1 kb), chemistry `r9`, median read Q9.6:
  SRR11908102 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 4.8% of reads, GATCANTC 1.4%):
  SRR11911111 (Illumina HiSeq 4000, 67.1M pairs in all; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908161 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713625.1 (Scaffold, strain=2018-W30; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Simb**: *Sarcodon imbricatus* (Agaricomycetes; group A and B). Isolate QHU1, SAMN40276278. Genome 33.9 Mb (genus median); genetic code 1.

- Nanopore, 5.12 Gb (151x, mean read 11.6 kb), chemistry `NA`, median read Q14.1:
  SRR28237251 (GridION, 2024; same BioSample) in PRJNA1083096: no paper found (searched by hand too)
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 52.7% of reads, GATCANTC 0.7%):
  SRR28238511 (Illumina NovaSeq 6000, 33.0M pairs in all; same BioSample) in PRJNA1083096: no paper found (searched by hand too)
- WGS:
  SRR28236934 (Illumina NovaSeq 6000, 22.2M pairs in all; same BioSample) in PRJNA1083096: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### hw-02

Hi-C and WGS; 3 species of 38.6 to 57.3 Mb; 17.4 GB to download. Hi-C libraries: hic-dpnii,hic-none.

**Gapp**: *Ganoderma applanatum* (Agaricomycetes; group A and B). Isolate G71, SAMN21031235. Genome 49.0 Mb (genus median); genetic code 1.

- Nanopore, 9.60 Gb (196x, mean read 16.2 kb), chemistry `r9`, median read Q9.8:
  SRR19348984 (PromethION, 2022; same BioSample) in PRJNA747759: [18] (likely)
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 27.4% of reads, GATCANTC 0.7%):
  SRR19142744 (Illumina NovaSeq 6000, 63.8M pairs in all; same BioSample) in PRJNA747759: [18] (likely)
- WGS:
  SRR19350610 (HiSeq X Ten, 24.5M pairs in all; same BioSample) in PRJNA747759: [18] (likely)
- No assembly of the species in NCBI to compare with.
- BUSCO `polyporaceae_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Polyporales*).
- Note: genome size the genus' median: no assembly of the species.

**Mruf**: *Morchella rufobrunnea* (Pezizomycetes; group A). Isolate 2019-VR, SAMN15053165. Genome 57.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.13 Gb (89x, mean read 21.6 kb), chemistry `r9`, median read Q9.3:
  SRR11908100 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- Hi-C, enzymes `none` (no junction of a known enzyme; GATCGATC in 0.5% of reads, GATCANTC 0.7%; 19% of mapped pairs far apart or on two sequences):
  SRR11911110 (Illumina HiSeq 4000, 72.6M pairs in all; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908160 (Illumina HiSeq 4000, 21.9M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713595.1 (Scaffold, strain=2019-VR; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Tcor**: *Trichoderma cornu-damae* (Sordariomycetes; group A). Isolate KA19-0412C, SAMN19791815. Genome 38.6 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.89 Gb (75x, mean read 11.0 kb), chemistry `r9`, median read Q11.8:
  SRR18250172 (GridION, 2022; same BioSample) in PRJNA739541: [19], [20]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 17.8% of reads, GATCANTC 1.1%):
  SRR18250170 (Illumina NovaSeq 6000, 169.7M pairs in all; same BioSample) in PRJNA739541: [19], [20]
- WGS:
  SRR18250171 (HiSeq X Ten, 35.9M pairs in all; same BioSample) in PRJNA739541: [19], [20]
- Compare with GCA_020631695.1 (Chromosome, strain=KA19-0412C; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### hw-03

Hi-C and WGS; 3 species of 22.8 to 53.3 Mb; 14.5 GB to download. Hi-C libraries: hic-dpnii,hic-msei.

**Glin**: *Ganoderma lingzhi* (Agaricomycetes; group A). Isolate G78_2, SAMN21031237. Genome 50.8 Mb, 13 chromosomes; genetic code 1.

- Nanopore, 7.56 Gb (149x, mean read 20.7 kb), chemistry `r9`, median read Q12.0:
  SRR19348985 (PromethION, 2022; same BioSample) in PRJNA747759: [18] (likely)
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 13.7% of reads, GATCANTC 0.6%):
  SRR19142746 (Illumina NovaSeq 6000, 34.3M pairs in all; same BioSample) in PRJNA747759: [18] (likely)
- WGS:
  SRR19350612 (HiSeq X Ten, 19.0M pairs in all; same BioSample) in PRJNA747759: [18] (likely)
- Compare with GCA_047651895.1 (Chromosome, strain=GL0102; the species' reference, another strain).
- BUSCO `polyporaceae_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Polyporales*).

**Kman**: *Kwoniella mangrovensis* (Tremellomycetes; group A). Isolate CBS 8507, SAMN01932738. Genome 22.8 Mb; genetic code 1.

- Nanopore, 6.95 Gb (305x, mean read 4.4 kb), chemistry `r9`, median read Q11.2:
  SRR27408134 (MinION, 2024; same BioSample) in PRJNA191223: [21]
- Hi-C, enzymes `MseI` (TTATAA junctions in 20% of reads (2.2x a shuffled motif); GATCGATC in 0.5% of reads, GATCANTC 1.6%; 33% of mapped pairs far apart or on two sequences):
  SRR27480684 (Illumina HiSeq 2500, 0.3M pairs in all; same BioSample) in PRJNA1063268: [16]
- WGS:
  SRR798235 (Illumina HiSeq 2000, 5.1M pairs in all; same BioSample) in PRJNA191223: [21]
- Compare with GCA_000507465.4 (Chromosome, strain=CBS 8507; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Msex**: *Morchella sextelata* (Pezizomycetes; group A). Isolate 2015-114, SAMN15053163. Genome 53.3 Mb (median of assemblies), 26 chromosomes; genetic code 1.

- Nanopore, 6.28 Gb (118x, mean read 22.7 kb), chemistry `r9`, median read Q9.8:
  SRR11908103 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 6.7% of reads, GATCANTC 1.8%):
  SRR11911112 (Illumina HiSeq 4000, 71.5M pairs in all; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908162 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713665.1 (Contig, strain=2015-114; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### hr-01

Hi-C and RNA-seq; 3 species of 12.3 to 44.5 Mb; 8.7 GB to download. Hi-C libraries: hic-dpnii,hic-dpnii-hinfi.

**Bden**: *Batrachochytrium dendrobatidis* (Chytridiomycetes; group A). Isolate JEL423, SAMN41382677. Genome 23.8 Mb (median of assemblies), 18 chromosomes; genetic code 1.

- Nanopore, 1.19 Gb (50x, mean read 2.7 kb), chemistry `r9`, median read Q11.4:
  SRR29008724 (PromethION, 2024; same BioSample) in PRJNA1111108: [22], [23]
- Hi-C, enzymes `DpnII,HinfI` (Arima's two enzymes: GATCGATC in 3.1% of reads, GATCANTC 3.8%):
  SRR29008723 (Illumina NovaSeq 6000, 166.0M pairs in all; same BioSample) in PRJNA1111108: [22], [23]
- RNA-seq:
  SRR16956420, SRR16956421 (Illumina HiSeq 2000, 60.8M pairs in all; same strain, another study) in PRJNA326253: [24] (published 2017, before the runs' release in 2021); also cited by [25]
- Compare with GCA_048537975.1 (Chromosome, strain=JEL423; the same strain).
- BUSCO `chytridiomycota_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).

**Hocc**: *Hanseniaspora occidentalis* (Saccharomycetes; group A). Isolate NRRL-Y-7946, SAMN47378897. Genome 12.3 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 0.25 Gb (20x, mean read 5.1 kb), chemistry `NA`, median read Q13.8:
  SRR32695974 (GridION, 2025; same BioSample) in PRJNA961205: [26]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 23.2% of reads, GATCANTC 0.7%):
  SRR32695971 (NextSeq 500, 30.4M pairs in all; same BioSample) in PRJNA961205: [26]
- RNA-seq:
  SRR32695972 (NextSeq 500, 48.7M pairs in all; same BioSample) in PRJNA961205: [26]
- Compare with GCA_050230685.1 (Chromosome, strain=NRRL Y-7946; the same strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).
- Note: chemistry: median read Q13.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Vboh**: *Verpa bohemica* (Pezizomycetes; group A). Isolate 21108,by Wei Liu, SAMN31858734. Genome 44.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.66 Gb (150x, mean read 9.5 kb), chemistry `r9`, median read Q11.8:
  SRR22519307 (PromethION, 2025; same BioSample) in PRJNA904943: [27]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 59.0% of reads, GATCANTC 1.1%):
  SRR31828003 (MGISEQ-2000RS, 108.1M pairs in all; same BioSample) in PRJNA904943: [27]
- RNA-seq:
  SRR22519303 (Illumina HiSeq 4000, 15.6M pairs in all; same BioSample) in PRJNA904943: [27]
- Compare with GCA_033030345.1 (Contig, strain=No. 21108; the species' reference, another strain).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### hr-02

Hi-C and RNA-seq; 2 species of 41.4 to 45.3 Mb; 10.4 GB to download. Hi-C libraries: hic.

**Slat**: *Sparassis latifolia* (Agaricomycetes; group A). Isolate Minxiu No.1,SP-C, SAMN17108251. Genome 41.4 Mb, 12 chromosomes; genetic code 1.

- Nanopore, 8.86 Gb (214x, mean read 7.4 kb), chemistry `r9`, median read Q9.7:
  SRR13271199 (MinION, 2024; same BioSample) in PRJNA686158: [28] (published 2021, before the runs' release in 2024)
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 58.0% of reads, GATCANTC 1.2%):
  SRR13271200 (Illumina MiSeq, 39.5M pairs in all; same BioSample) in PRJNA686158: [28] (published 2021, before the runs' release in 2024)
- RNA-seq:
  SRR14416856, SRR14416857 (Illumina HiSeq 2000, 25.8M pairs in all; same strain, another study) in PRJNA727221: [29]
- Compare with GCA_018466975.1 (Chromosome, strain=Minxiu No.1; the reads' own BioSample).
- BUSCO `polyporales_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Polyporales*).

**Vcon**: *Verpa conica* (Pezizomycetes; group A). Isolate 21120,by Wei Liu, SAMN31858737. Genome 45.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.89 Gb (130x, mean read 8.1 kb), chemistry `r9`, median read Q11.6:
  SRR22519304 (PromethION, 2025; same BioSample) in PRJNA904943: [27]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 55.2% of reads, GATCANTC 1.4%):
  SRR31828004 (Illumina HiSeq 4000, 192.0M pairs in all; same BioSample) in PRJNA904943: [27]
- RNA-seq:
  SRR22519300 (Illumina HiSeq 4000, 15.6M pairs in all; same BioSample) in PRJNA904943: [27]
- Compare with GCA_033030425.1 (Contig, strain=No. 21110; the species' reference, another strain).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### h-01

Hi-C; 4 species of 11 to 12.4 Mb; 4.6 GB to download. Hi-C libraries: hic-dpnii,hic-dpnii-hinfi.

**Bcal**: *Barnettozyma californica* (Saccharomycetes; group A). Isolate UCD09, SAMN49879171. Genome 11.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.60 Gb (137x, mean read 5.7 kb), chemistry `r9`, median read Q10.5:
  SRR34718297 (MinION, 2025; same BioSample) in PRJNA1289080: [30]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 24.5% of reads, GATCANTC 2.1%):
  SRR34702554 (Illumina NovaSeq X, 29.5M pairs in all; same BioSample) in PRJNA1289080: [30]
- Compare with GCA_003123585.1 (Scaffold, strain=UCD09; the same strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Gbot**: *Gotozyma botsteinii* (Saccharomycetes; group A). Isolate CBS 16679, SAMN49879172. Genome 11.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.31 Gb (210x, mean read 2.5 kb), chemistry `r9`, median read Q11.1:
  SRR34718296 (MinION, 2025; same BioSample) in PRJNA1289080: [30]
- Hi-C, enzymes `DpnII,HinfI` (Arima's two enzymes: GATCGATC in 20.1% of reads, GATCANTC 10.3%):
  SRR34702553 (Illumina NovaSeq X, 28.4M pairs in all; same BioSample) in PRJNA1289080: [30]
- Compare with GCA_020280145.1 (Scaffold, strain=1118; the species' reference, another strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Lque**: *Liangdongia quercuum* (Saccharomycetes; group A). Isolate CBS 2283, SAMN49879173. Genome 11.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.69 Gb (58x, mean read 6.9 kb), chemistry `NA`, median read Q14.2:
  SRR34718295 (MinION, 2025; same BioSample) in PRJNA1289080: [30]
- Hi-C, enzymes `DpnII,HinfI` (Arima's two enzymes: GATCGATC in 13.3% of reads, GATCANTC 8.6%):
  SRR34702552 (Illumina NovaSeq X, 19.3M pairs in all; same BioSample) in PRJNA1289080: [30]
- Compare with GCA_030579675.1 (Scaffold, strain=NRRL YB-4281; the species' reference, another strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).
- Note: chemistry: median read Q14.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Wcan**: *Wickerhamomyces canadensis* (Saccharomycetes; group A). Isolate CBS 1992, SAMN49879174. Genome 12.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 11.07 Gb (893x, mean read 13.2 kb), chemistry `r9`, median read Q10.6:
  SRR34718294 (MinION, 2025; same BioSample) in PRJNA1289080: [30]
- Hi-C, enzymes `DpnII,HinfI` (Arima's two enzymes: GATCGATC in 10.2% of reads, GATCANTC 7.0%):
  SRR34702551 (Illumina NovaSeq X, 44.8M pairs in all; same BioSample) in PRJNA1289080: [30]
- Compare with GCA_003707015.3 (Scaffold, strain=NRRL Y-1888; the species' reference, another strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

### wr-01

WGS and RNA-seq; 5 species of 9.2 to 10.7 Mb; 7.2 GB to download. Hi-C libraries: none.

**Bcus**: *Brettanomyces custersianus* (Pichiomycetes; group A). Isolate CBS 4805, SAMN12257688. Genome 10.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.35 Gb (129x, mean read 7.5 kb), chemistry `r9`, median read Q7.9:
  SRR9914682 (MinION, 2019; same BioSample) in PRJNA554210: [31]
- WGS:
  SRR9679956 (Illumina MiSeq, 5.5M pairs in all; same BioSample) in PRJNA554210: [31]
- RNA-seq:
  SRR3955477 (Illumina HiSeq 2500, 20.2M pairs in all; same strain, another study) in PRJNA335567: [32]
- Compare with GCA_011074765.1 (Contig, strain=CBS 4805; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Dzey**: *Dujonia zeylanoides* (Pichiomycetes; group A). Isolate DSM 70185, SAMN41227998. Genome 10.7 Mb, 8 chromosomes; genetic code 12.

- Nanopore, 21.13 Gb (1979x, mean read 2.3 kb), chemistry `r9`, median read Q12.4:
  SRR29451286 (GridION, 2025; same BioSample) in PRJNA1107493: [33]
- WGS:
  SRR29451287 (Illumina HiSeq 2500, 23.5M pairs in all; same BioSample) in PRJNA1107493: [33]
- RNA-seq:
  SRR28883310, SRR28883311 (Illumina NovaSeq 6000, 7.3M pairs in all; same study, same strain) in PRJNA1107493: [33]
- Compare with GCA_051530125.1 (Chromosome, strain=DSM 70185; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Kpha**: *Komagataella phaffii* (Pichiomycetes; group A). Isolate CBS 7435, SAMEA110278500. Genome 9.2 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 0.83 Gb (90x, mean read 11.4 kb), chemistry `r9`, median read Q10.4:
  ERR9924610 (MinION, 2022; same BioSample) in PRJEB54592: [34]
- WGS:
  ERR9924586 (Illumina NovaSeq 6000, 21.6M pairs in all; same BioSample) in PRJEB54592: [34]
- RNA-seq:
  ERR9924608, ERR9924609 (Illumina NovaSeq 6000, 82.4M pairs in all; same study, same strain) in PRJEB54592: [34]
- Compare with GCA_000223565.1 (Chromosome, strain=CBS 7435; the same strain).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Masi**: *Martiniozyma asiatica (nom. inval.)* (Pichiomycetes; group A). Isolate MA-8, SAMD00197833. Genome 10.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.77 Gb (168x, mean read 5.2 kb), chemistry `r9`, median read Q10.3:
  DRR212826 (MinION, 2023; same BioSample) in PRJDB9099: [35]
- WGS:
  DRR212820 (Illumina MiSeq, 4.7M pairs in all; same BioSample) in PRJDB9099: [35]
- RNA-seq:
  DRR212832 (NextSeq 500, 26.7M pairs in all; same study, same strain) in PRJDB9099: [35]
- Compare with GCA_037044635.1 (Scaffold, strain=MA-8; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Sbac**: *Starmerella bacillaris* (Dipodascomycetes; group A). Isolate SB-73, SAMD00197837. Genome 9.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.21 Gb (129x, mean read 8.0 kb), chemistry `r9`, median read Q11.3:
  DRR212830 (MinION, 2023; same BioSample) in PRJDB9099: [35]
- WGS:
  DRR212824 (Illumina MiSeq, 4.3M pairs in all; same BioSample) in PRJDB9099: [35]
- RNA-seq:
  DRR212836 (NextSeq 500, 26.7M pairs in all; same study, same strain) in PRJDB9099: [35]
- Compare with GCA_037102755.1 (Contig, strain=SB-73; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

### wr-02

WGS and RNA-seq; 5 species of 10.9 to 12.9 Mb; 8 GB to download. Hi-C libraries: none.

**Clus**: *Clavispora lusitaniae* (Pichiomycetes; group A). Isolate L17, SAMN08565644. Genome 11.9 Mb (median of assemblies), 8 chromosomes; genetic code 12.

- Nanopore, 2.77 Gb (232x, mean read 10.1 kb), chemistry `r9`, median read Q9.3:
  SRR8670232 (MinION, 2020; same BioSample) in PRJNA433226: [36] (published 2018, before the runs' release in 2020), [37]; also cited by [38]
- WGS:
  SRR6749943 (NextSeq 500, 4.7M pairs in all; same BioSample) in PRJNA433226: [36], [37]; also cited by [38]
- RNA-seq:
  SRR6807389, SRR6807390 (NextSeq 500, 39.2M pairs in all; same study, same strain) in PRJNA433226: [36] (published 2018, before the runs' release in 2020), [37]; also cited by [38]
- Compare with GCA_003675555.2 (Contig, strain=L17; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).

**Lpar**: *Lodderomyces parapsilosis* (Pichiomycetes; group A). Isolate SR23, CBS 7157, SAMEA115395172. Genome 12.9 Mb (median of assemblies), 8 chromosomes; genetic code 12.

- Nanopore, 4.96 Gb (384x, mean read 8.0 kb), chemistry `r9`, median read Q6.7:
  ERR12736264 (MinION, 2024; same BioSample) in PRJEB65074: [39]
- WGS:
  ERR12736259 (Illumina NovaSeq 6000, 37.2M pairs in all; same BioSample) in PRJEB65074: [39]
- RNA-seq:
  ERR12736360, ERR12736361 (Illumina NovaSeq 6000, 71.9M pairs in all; same strain, another study) in PRJEB73768: [39]
- Compare with GCA_963989715.1 (Complete Genome, strain=SR23, CBS 7157; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `lodderomyces_elongisporus` (shares *Lodderomyces*).

**Mser**: *Monosporozyma servazzii* (Saccharomycetes; group A). Isolate CLIB189, SAMEA115405858. Genome 12.3 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 1.95 Gb (159x, mean read 3.3 kb), chemistry `r9`, median read Q6.6:
  ERR12742699 (GridION, 2024; same BioSample) in PRJEB73841: [40]
- WGS:
  ERR12742700 (Illumina NovaSeq 6000, 11.9M pairs in all; same BioSample) in PRJEB73841: [40]
- RNA-seq:
  ERR14128257 (Illumina NovaSeq 6000, 52.7M pairs in all; same BioSample) in PRJEB73841: [40]
- Compare with GCA_964275055.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Pklu**: *Pichia kluyveri* (Pichiomycetes; group A). Isolate PK-24, SAMD00197836. Genome 10.9 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 1.44 Gb (132x, mean read 5.9 kb), chemistry `r9`, median read Q11.3:
  DRR212829 (MinION, 2023; same BioSample) in PRJDB9099: [35]
- WGS:
  DRR212823 (Illumina MiSeq, 3.5M pairs in all; same BioSample) in PRJDB9099: [35]
- RNA-seq:
  DRR212835 (NextSeq 500, 26.3M pairs in all; same study, same strain) in PRJDB9099: [35]
- Compare with GCA_037102705.1 (Contig, strain=PK-24; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Seub**: *Saccharomyces eubayanus* (Saccharomycetes; group A). Isolate no strain given, SAMN03859910. Genome 11.7 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 0.76 Gb (65x, mean read 13.1 kb), chemistry `r9`, median read Q11.5:
  SRR22064371 (MinION, 2022; same BioSample) in PRJNA894214: [41]
- WGS:
  SRR25222050 (Illumina NovaSeq 6000, 6.2M pairs in all; same BioSample) in PRJNA894214: [41]
- RNA-seq:
  SRR22064353, SRR22064354 (Illumina NovaSeq 6000, 28.2M pairs in all; same BioSample) in PRJNA894214: [41]
- Compare with GCA_918265445.2 (Scaffold, ecotype=Holarctic; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `saccharomyces_cerevisiae_S288C` (shares *Saccharomyces*).

### wr-03

WGS and RNA-seq; 5 species of 12 to 14.3 Mb; 8.7 GB to download. Hi-C libraries: none.

**Calb**: *Candida albicans* (Pichiomycetes; group A). Isolate AB1329,RED-Cas9 MRS targeted g3, SAMN53807989. Genome 14.3 Mb, 8 chromosomes, ploidy 2; genetic code 12.

- Nanopore, 1.68 Gb (117x, mean read 17.4 kb), chemistry `r10`, median read Q16.1:
  SRR36379818 (GridION, 2026; same BioSample) in PRJNA1377917: [42]
- WGS:
  SRR36382390 (Illumina NovaSeq X Plus, 12.2M pairs in all; same BioSample) in PRJNA1377917: [42]
- RNA-seq:
  SRR36426755, SRR36426756 (Illumina NovaSeq X Plus, 48.3M pairs in all; same BioSample) in PRJNA1377917: [42]
- Compare with GCA_000182965.3 (Chromosome, strain=SC5314; the species' reference, another strain).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Candida albicans*).

**Caur**: *Candidozyma auris* (Pichiomycetes; group A). Isolate B11220, SAMN05379608. Genome 12.2 Mb, 7 chromosomes; genetic code 12.

- Nanopore, 0.62 Gb (50x, mean read 10.3 kb), chemistry `r9`, median read Q10.7:
  SRR13290286, SRR13290287, SRR13290288 (MinION, 2021; same BioSample) in PRJNA328792: [43] (published 2017, before the runs' release in 2021), [44] (published 2018, before the runs' release in 2021); also cited by [38], [45], [46]
- WGS:
  SRR14906880 (Illumina MiSeq, 2.1M pairs in all; same BioSample) in PRJNA328792: [43] (published 2017, before the runs' release in 2021), [44] (published 2018, before the runs' release in 2021); also cited by [38], [45], [46]
- RNA-seq:
  SRR18847667, SRR18847668 (Illumina HiSeq 2500, 41.6M pairs in all; same strain, another study) in PRJNA830280: [47]
- Compare with GCA_003013715.2 (Complete Genome, strain=B11220; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).

**Muni**: *Monosporozyma unispora* (Saccharomycetes; group A). Isolate CLIB234, SAMEA115358597. Genome 12.7 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 1.35 Gb (106x, mean read 7.2 kb), chemistry `r9`, median read Q6.6:
  ERR12712340 (GridION, 2024; same BioSample) in PRJEB73378: [40]
- WGS:
  ERR12712341 (Illumina NovaSeq 6000, 12.8M pairs in all; same BioSample) in PRJEB73378: [40]
- RNA-seq:
  ERR14146442 (Illumina NovaSeq 6000, 76.4M pairs in all; same BioSample) in PRJEB73378: [40]
- Compare with GCA_964275045.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Sjap**: *Schizosaccharomyces japonicus* (Schizosaccharomycetes; group A). Isolate yFS275, SAMN36377301. Genome 14.1 Mb (median of assemblies), 3 chromosomes; genetic code 1.

- Nanopore, 79.80 Gb (5676x, mean read 37.2 kb), chemistry `NA`, median read Q14.5:
  SRR25243140 (PromethION, 2023; same BioSample) in PRJNA992933: [48] (likely)
- WGS:
  SRR25243143 (Illumina NovaSeq 6000, 10.0M pairs in all; same BioSample) in PRJNA992933: [48] (likely)
- RNA-seq:
  SRR100069, SRR100070 (Illumina Genome Analyzer II, 13.7M pairs in all; same strain, another study) in PRJNA53947: [49]
- Compare with GCA_032883015.1 (Complete Genome, strain=yFS275; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `schizosaccharomyces_pombe` (shares *Schizosaccharomyces*).
- Note: chemistry: median read Q14.5: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Spar**: *Saccharomyces paradoxus* (Saccharomycetes; group A). Isolate CBS432, SAMEA2757769. Genome 12.0 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 0.21 Gb (17x, mean read 14.7 kb), chemistry `r9`, median read Q4.5:
  ERR1883385, ERR1883386, ERR1883387, ERR1883393, ERR1883395, ERR1883396 (MinION, 2017; same BioSample) in PRJEB19900: [50], [51]; also cited by [52], [53]
- WGS:
  ERR1938684 (Illumina MiSeq, 6.4M pairs in all; same BioSample) in PRJEB19900: [50], [51]; also cited by [52], [53]
- RNA-seq:
  SRR16820435, SRR16820436 (Illumina HiSeq 4000, 10.9M pairs in all; same strain, another study) in PRJNA778214: [54]
- Compare with GCA_002079055.1 (Chromosome, strain=CBS432; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `saccharomyces_cerevisiae_S288C` (shares *Saccharomyces*).
- Note: chemistry: 2D reads (R7.3 or R9 2D, 2015-2017).

### wr-04

WGS and RNA-seq; 5 species of 11.9 to 15.4 Mb; 9.6 GB to download. Hi-C libraries: none.

**Lbei**: *Lodderomyces beijingensis* (Pichiomycetes; group A). Isolate CBS 14171, SAMEA115394517. Genome 15.1 Mb, 8 chromosomes; genetic code 12.

- Nanopore, 4.20 Gb (278x, mean read 12.0 kb), chemistry `NA`, median read Q13.7:
  ERR12735329 (MinION, 2024; same BioSample) in PRJEB72723: [55]
- WGS:
  ERR12735128 (Illumina NovaSeq 6000, 49.3M pairs in all; same BioSample) in PRJEB72723: [55]
- RNA-seq:
  ERR12735332 (Illumina NovaSeq 6000, 36.1M pairs in all; same BioSample) in PRJEB72723: [55]
- Compare with GCA_963989305.1 (Complete Genome, strain=CBS 14171; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `lodderomyces_elongisporus` (shares *Lodderomyces*).
- Note: chemistry: median read Q13.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Mhum**: *Maudiozyma humilis* (Saccharomycetes; group A). Isolate KH-74, SAMD00197838. Genome 14.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.01 Gb (135x, mean read 5.0 kb), chemistry `r9`, median read Q10.9:
  DRR212831 (MinION, 2023; same BioSample) in PRJDB9099: [35]
- WGS:
  DRR212825 (Illumina MiSeq, 4.2M pairs in all; same BioSample) in PRJDB9099: [35]
- RNA-seq:
  DRR212837 (NextSeq 500, 23.5M pairs in all; same study, same strain) in PRJDB9099: [35]
- Compare with GCA_037102785.1 (Scaffold, strain=KH-74; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Scra**: *Saccharomycopsis crataegensis* (Saccharomycetes; group A). Isolate SC-9, SAMD00197834. Genome 15.4 Mb (median of assemblies); genetic code 12.

- Nanopore, 2.61 Gb (170x, mean read 6.3 kb), chemistry `r9`, median read Q10.5:
  DRR212827 (MinION, 2023; same BioSample) in PRJDB9099: [35]
- WGS:
  DRR212821 (Illumina MiSeq, 4.3M pairs in all; same BioSample) in PRJDB9099: [35]
- RNA-seq:
  DRR212833 (NextSeq 500, 25.1M pairs in all; same study, same strain) in PRJDB9099: [35]
- Compare with GCA_037102585.1 (Scaffold, strain=SC-9; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Skud**: *Saccharomyces kudriavzevii* (Saccharomycetes; group A). Isolate CR85, SAMN09650452. Genome 11.9 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 4.15 Gb (349x, mean read 4.3 kb), chemistry `r9`, median read Q12.4:
  SRR7517606 (MinION, 2018; same BioSample) in PRJNA480800: [56]
- WGS:
  ERR3141579 (Illumina MiSeq, 18.6M pairs in all; same BioSample) in PRJEB31099: [57]
- RNA-seq:
  SRR7757122, SRR7757123 (NextSeq 500, 44.0M pairs in all; same BioSample) in PRJNA487511: [58]
- Compare with GCA_900682695.1 (Chromosome, strain=CR85; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `saccharomyces_cerevisiae_S288C` (shares *Saccharomyces*).

**Ssti**: *Scheffersomyces stipitis* (Pichiomycetes; group A). Isolate NRRL Y-7124, SAMN14310124. Genome 15.4 Mb, 7 chromosomes; genetic code 12.

- Nanopore, 2.99 Gb (194x, mean read 14.2 kb), chemistry `r9`, median read Q9.3:
  SRR37071544 (MinION, 2026; same BioSample) in PRJNA609885: [59] (published 2021, before the runs' release in 2026), [60]
- WGS:
  SRR37071545 (Illumina MiSeq, 3.4M pairs in all; same BioSample) in PRJNA609885: [59] (published 2021, before the runs' release in 2026), [60]
- RNA-seq:
  SRR8420582 (Illumina HiSeq 2500, 59.8M pairs in all; same strain, another study) in PRJNA455446: no paper found (searched by hand too); related: [59]
- Compare with GCA_016859295.1 (Chromosome, strain=NRRL Y-7124; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `pichia_stipitis` (shares *Scheffersomyces stipitis*).

### wr-05

WGS and RNA-seq; 5 species of 16.3 to 19.5 Mb; 9.7 GB to download. Hi-C libraries: none.

**Cspe**: *Cutaneotrichosporon spelunceum* (Tremellomycetes; group A). Isolate HIS016, SAMD00597902. Genome 19.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.52 Gb (79x, mean read 2.8 kb), chemistry `r9`, median read Q30.0:
  DRR469472 (GridION, 2023; same BioSample) in PRJDB15446: [61]
- WGS:
  DRR469466 (NextSeq 550, 15.5M pairs in all; same BioSample) in PRJDB15446: [61]
- RNA-seq:
  DRR469480 (NextSeq 550, 12.4M pairs in all; same BioSample) in PRJDB15446: [61]
- Compare with GCA_030805415.1 (Contig, strain=HIS016; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Mcap**: *Magnusiomyces capitatus* (Dipodascomycetes; group A). Isolate no strain given, SAMEA4787557. Genome 19.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.88 Gb (45x, mean read 7.1 kb), chemistry `r9`, median read Q11.2:
  ERR2752035, ERR2752084 (MinION, 2018; same BioSample) in PRJEB27745: [62] (published 2014, before the runs' release in 2018), [63]
- WGS:
  ERR2737224 (Illumina HiSeq 2000, 23.8M pairs in all; same BioSample) in PRJEB27745: [62] (published 2014, before the runs' release in 2018), [63]
- RNA-seq:
  ERR2752165 (Illumina HiSeq 2000, 28.9M pairs in all; same BioSample) in PRJEB27745: [62] (published 2014, before the runs' release in 2018), [63]
- Compare with GCA_900497725.1 (Contig, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

**MetsSpNBRC1150**: *Metschnikowia sp. NBRC 115071* (Pichiomycetes; group A and B). Isolate NBRC 115071, SAMD00633270. Genome 16.3 Mb (genus median); genetic code 12.

- Nanopore, 4.71 Gb (289x, mean read 5.7 kb), chemistry `r9`, median read Q12.0:
  DRR494366 (MinION, 2025; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- WGS:
  DRR494365 (DNBSEQ-G400, 27.6M pairs in all; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- RNA-seq:
  DRR495165 (DNBSEQ-G400, 21.3M pairs in all; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- No assembly of the species in NCBI to compare with.
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).
- Note: genome size the genus' median: no assembly of the species.

**Pphy**: *Parajaminaea phylloscopi* (Exobasidiomycetes; group A). Isolate CBS 14087, SAMEA115807782. Genome 18.3 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 3.00 Gb (164x, mean read 3.9 kb), chemistry `NA`, median read Q13.1:
  ERR15532037 (MinION, 2025; same BioSample) in PRJEB77304: [65]
- WGS:
  ERR15532038 (Illumina NovaSeq 6000, 49.3M pairs in all; same BioSample) in PRJEB77304: [65]
- RNA-seq:
  ERR15532039 (Illumina NovaSeq 6000, 41.2M pairs in all; same BioSample) in PRJEB77304: [65]
- Compare with GCA_976943335.1 (Complete Genome, strain=CBS 14087; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).
- Note: chemistry: median read Q13.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Skan**: *Sympodiomycopsis kandeliae* (Exobasidiomycetes; group A). Isolate CBS 11676, SAMEA115807780. Genome 19.2 Mb, 6 chromosomes; genetic code 1.

- Nanopore, 4.11 Gb (213x, mean read 3.9 kb), chemistry `NA`, median read Q13.5:
  ERR15532030 (MinION, 2025; same BioSample) in PRJEB77302: [65]
- WGS:
  ERR15532032 (Illumina NovaSeq 6000, 48.1M pairs in all; same BioSample) in PRJEB77302: [65]
- RNA-seq:
  ERR15532033 (Illumina NovaSeq 6000, 42.1M pairs in all; same BioSample) in PRJEB77302: [65]
- Compare with GCA_976943355.1 (Complete Genome, strain=CBS 11676; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).
- Note: chemistry: median read Q13.5: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### wr-06

WGS and RNA-seq; 5 species of 16.3 to 20.5 Mb; 11.2 GB to download. Hi-C libraries: none.

**Ccav**: *Cutaneotrichosporon cavernicola* (Tremellomycetes; group A). Isolate HIS019, SAMD00597898. Genome 20.2 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 0.72 Gb (36x, mean read 2.2 kb), chemistry `r9`, median read Q30.0:
  DRR469468 (MinION, 2023; same BioSample) in PRJDB15446: [61]
- WGS:
  DRR469462 (NextSeq 550, 9.5M pairs in all; same BioSample) in PRJDB15446: [61]
- RNA-seq:
  DRR469476 (NextSeq 550, 14.2M pairs in all; same BioSample) in PRJDB15446: [61]
- Compare with GCA_030864355.1 (Complete Genome, strain=HIS019; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Jpal**: *Jaminaea pallidilutea* (Exobasidiomycetes; group A). Isolate CBS 14684, SAMEA115807781. Genome 17.2 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 2.68 Gb (155x, mean read 5.0 kb), chemistry `r9`, median read Q11.5:
  ERR15532034 (MinION, 2025; same BioSample) in PRJEB77303: [65]
- WGS:
  ERR15532035 (Illumina NovaSeq 6000, 8.6M pairs in all; same BioSample) in PRJEB77303: [65]
- RNA-seq:
  ERR15532036 (Illumina NovaSeq 6000, 38.2M pairs in all; same BioSample) in PRJEB77303: [65]
- Compare with GCA_976943345.1 (Complete Genome, strain=CBS 14684; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**MetscSpNBRC11502**: *Metschnikowia sp. NBRC 115076* (Pichiomycetes; group A and B). Isolate NBRC 115076, SAMD00634126. Genome 16.3 Mb (genus median); genetic code 12.

- Nanopore, 1.29 Gb (79x, mean read 1.4 kb), chemistry `r9`, median read Q11.3:
  DRR495230 (MinION, 2025; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- WGS:
  DRR495229 (DNBSEQ-G400, 13.8M pairs in all; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- RNA-seq:
  DRR495231 (DNBSEQ-G400, 19.6M pairs in all; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- No assembly of the species in NCBI to compare with.
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).
- Note: genome size the genus' median: no assembly of the species.

**Mfun**: *Magnusiomyces fungicola* (Dipodascomycetes; group A). Isolate no strain given, SAMEA5207816. Genome 20.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.01 Gb (149x, mean read 9.7 kb), chemistry `r9`, median read Q5.5:
  ERR3046967 (MinION, 2019; same BioSample) in PRJEB30635: [66]
- WGS:
  ERR3046939 (Illumina HiSeq 2000, 20.2M pairs in all; same BioSample) in PRJEB30635: [66]
- RNA-seq:
  ERR3046965 (Illumina NovaSeq 6000, 19.0M pairs in all; same BioSample) in PRJEB30635: [66]
- Compare with GCA_900654225.1 (Contig, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

**Ylip**: *Yarrowia lipolytica* (Dipodascomycetes; group A). Isolate W29,w37-5, SAMN56751250. Genome 20.5 Mb, 6 chromosomes; genetic code 1.

- Nanopore, 9.04 Gb (441x, mean read 6.1 kb), chemistry `NA`, median read Q13.9:
  SRR37832829 (MinION, 2026; same BioSample) in PRJNA1444363: [67]
- WGS:
  SRR37832888 (MGISEQ-2000RS, 8.1M pairs in all; same BioSample) in PRJNA1444363: [67]
- RNA-seq:
  SRR32558533, SRR32558534 (Illumina NovaSeq 6000, 55.3M pairs in all; same strain, another study) in PRJNA1231104: no paper found (searched by hand too)
- Compare with GCA_001307795.1 (Scaffold, strain=W29; the same strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Yarrowia lipolytica*).
- Note: chemistry: median read Q13.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### wr-07

WGS and RNA-seq; 5 species of 20.6 to 24.4 Mb; 12.3 GB to download. Hi-C libraries: none.

**CutaSpHIS471**: *Cutaneotrichosporon sp. HIS471* (Tremellomycetes; group A). Isolate HIS471, SAMD00597901. Genome 20.6 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.21 Gb (59x, mean read 1.0 kb), chemistry `r9`, median read Q30.0:
  DRR469471 (GridION, 2023; same BioSample) in PRJDB15446: [61]
- WGS:
  DRR469465 (NextSeq 550, 18.5M pairs in all; same BioSample) in PRJDB15446: [61]
- RNA-seq:
  DRR469479 (NextSeq 550, 11.2M pairs in all; same BioSample) in PRJDB15446: [61]
- Compare with GCA_030864385.1 (Complete Genome, strain=HIS471; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Jang**: *Jaminaea angkorensis* (Exobasidiomycetes; group A). Isolate CBS 10918, C5b, SAMEA115807991. Genome 20.7 Mb, 20 chromosomes; genetic code 1.

- Nanopore, 6.59 Gb (318x, mean read 11.8 kb), chemistry `r9`, median read Q12.1:
  ERR15532040 (MinION, 2025; same BioSample) in PRJEB35162: [65]
- WGS:
  ERR15532041 (Illumina HiSeq 2000, 65.4M pairs in all; same BioSample) in PRJEB35162: [65]
- RNA-seq:
  ERR15532042, ERR17032906 (Illumina NovaSeq 6000, 98.6M pairs in all; same BioSample) in PRJEB35162: [65]
- Compare with GCA_976943325.1 (Complete Genome, strain=CBS 10918, C5b; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Msua**: *Magnusiomyces suaveolens* (Dipodascomycetes; group A). Isolate no strain given, SAMEA4923894. Genome 24.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.85 Gb (76x, mean read 9.0 kb), chemistry `r9`, median read Q5.7:
  ERR3040055 (MinION, 2019; same BioSample) in PRJEB28673: [68]
- WGS:
  ERR3039972 (Illumina HiSeq 2000, 32.2M pairs in all; same BioSample) in PRJEB28673: [68]
- RNA-seq:
  ERR3039974 (Illumina NovaSeq 6000, 21.5M pairs in all; same BioSample) in PRJEB28673: [68]
- Compare with GCA_900642975.1 (Contig, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

**Ocor**: *Onygena corvina* (Eurotiomycetes; group A). Isolate CBS 281.48, SAMN51285767. Genome 21.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.55 Gb (117x, mean read 4.2 kb), chemistry `r9`, median read Q7.4:
  SRR35372072 (PromethION, 2025; same BioSample) in PRJNA1327576: [69]
- WGS:
  SRR35357591 (Illumina NovaSeq X, 5.1M pairs in all; same BioSample) in PRJNA1327576: [69]
- RNA-seq:
  SRR35357590 (Illumina NovaSeq X, 23.2M pairs in all; same BioSample) in PRJNA1327576: [69]
- Compare with GCA_051362545.1 (Contig, strain=CBS 281.48; the same strain).
- BUSCO `onygenales_odb12`; BRAKER3 with AUGUSTUS's `coccidioides_immitis` (shares *Onygenaceae*).

**Sppar**: *Sporobolomyces pararoseus* (Microbotryomycetes; group A). Isolate CJR, SAMN34895022. Genome 21.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.35 Gb (297x, mean read 10.6 kb), chemistry `r9`, median read Q10.5:
  SRR24459747 (PromethION, 2024; same BioSample) in PRJNA968044: [70]
- WGS:
  SRR24459746 (Illumina NovaSeq 6000, 23.0M pairs in all; same BioSample) in PRJNA968044: [70]
- RNA-seq:
  SRR30410557, SRR30410558 (Illumina NovaSeq 6000, 43.6M pairs in all; same BioSample) in PRJNA1152764: [71] (likely)
- Compare with GCA_046118745.1 (Contig, strain=CJR; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

### wr-08

WGS and RNA-seq; 5 species of 22.5 to 29.8 Mb; 14.7 GB to download. Hi-C libraries: none.

**Ache**: *Aspergillus chevalieri* (Eurotiomycetes; group A). Isolate M1, SAMD00269937. Genome 29.7 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 5.22 Gb (176x, mean read 4.4 kb), chemistry `r9`, median read Q10.4:
  DRR262019 (MinION, 2021; same BioSample) in PRJDB10979: [72]; also cited by [73]
- WGS:
  DRR262018 (Illumina NovaSeq 6000, 17.8M pairs in all; same BioSample) in PRJDB10979: [72]; also cited by [73]
- RNA-seq:
  DRR266545 (Illumina NovaSeq 6000, 14.1M pairs in all; same BioSample) in PRJDB10979: [72]; also cited by [73]
- Compare with GCA_016861735.1 (Complete Genome, strain=M1; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillus*).

**Apul**: *Aureobasidium pullulans* (Dothideomycetes; group A). Isolate EXF-150, SAMEA122093278. Genome 28.4 Mb (median of assemblies), 11 chromosomes; genetic code 1.

- Nanopore, 1.21 Gb (43x, mean read 8.0 kb), chemistry `r10`, median read Q22.4:
  ERR16979404 (PromethION, 2026; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- WGS:
  ERR16979762 (Illumina NovaSeq X, 35.6M pairs in all; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- RNA-seq:
  ERR17544152, ERR17544273 (Illumina NovaSeq X, 109.2M pairs in all; same strain, another study) in PRJEB115088: no paper found (searched by hand too); related: [74]
- Compare with GCA_982436715.1 (Chromosome, strain=EXF-150; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Smus**: *Sphaerulina musiva* (Dothideomycetes; group A). Isolate MN-5, SAMN45838151. Genome 29.8 Mb (median of assemblies), 13 chromosomes; genetic code 1.

- Nanopore, 2.49 Gb (84x, mean read 1.7 kb), chemistry `r10`, median read Q21.5:
  SRR31762685 (PromethION, 2024; same BioSample) in PRJNA1198341: [75]
- WGS:
  SRR31762697 (Illumina HiSeq X, 5.9M pairs in all; same BioSample) in PRJNA1198341: [75]
- RNA-seq:
  SRR30362931, SRR30362932 (Illumina HiSeq 1000, 50.1M pairs in all; same strain, another study) in PRJNA1152266: no paper found (searched by hand too)
- Compare with GCA_057427795.1 (Chromosome, strain=MN-5; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Sros**: *Sporobolomyces roseus* (Microbotryomycetes; group A). Isolate SR19, SAMN16526325. Genome 22.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.81 Gb (214x, mean read 12.9 kb), chemistry `r9`, median read Q11.3:
  SRR12969964 (PromethION, 2021; same BioSample) in PRJNA670926: [76]
- WGS:
  SRR12927876 (HiSeq X Ten, 9.3M pairs in all; same BioSample) in PRJNA670926: [76]
- RNA-seq:
  SRR12927900 (Illumina HiSeq 2500, 14.6M pairs in all; same BioSample) in PRJNA670926: [76]
- Compare with GCA_016617785.1 (Contig, strain=SR19; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**Zcul**: *Zancudomyces culisetae* (Harpellomycetes; group A). Isolate ARSEF-9014,HAW-14-8, SAMN48099576. Genome 27.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 29.07 Gb (1043x, mean read 5.9 kb), chemistry `r9`, median read Q12.0:
  SRR33263599 (PromethION, 2026; same BioSample) in PRJNA1254182: [77]
- WGS:
  SRR33260096 (Illumina NovaSeq 6000, 18.2M pairs in all; same BioSample) in PRJNA1254182: [77]
- RNA-seq:
  SRR33256489 (Illumina NovaSeq 6000, 22.9M pairs in all; same BioSample) in PRJNA1254182: [77]
- Compare with GCA_052426225.1 (Contig, strain=HAW-14-8; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).

### wr-09

WGS and RNA-seq; 5 species of 30.8 to 33.9 Mb; 17.6 GB to download. Hi-C libraries: none.

**Afis**: *Aspergillus fischeri* (Eurotiomycetes; group A). Isolate CBS 150749, SAMN42175037. Genome 31.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.14 Gb (68x, mean read 2.4 kb), chemistry `r10`, median read Q18.4:
  SRR29650806 (MinION, 2024; same BioSample) in PRJNA1129834: [78]
- WGS:
  SRR29650805 (Illumina NovaSeq 6000, 28.1M pairs in all; same BioSample) in PRJNA1129834: [78]
- RNA-seq:
  SRR29650891, SRR29650892 (Illumina NovaSeq 6000, 95.6M pairs in all; same BioSample) in PRJNA1129834: [78]
- Compare with GCA_000149645.4 (Scaffold, strain=NRRL 181; the species' reference, another strain).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillus subgen. Fumigati*).

**Cfim**: *Ceratocystis fimbriata* (Sordariomycetes; group A). Isolate CMW 14799, SAMN63042865. Genome 30.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.32 Gb (108x, mean read 6.5 kb), chemistry `r9`, median read Q11.5:
  SRR40646155 (MinION, 2026; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- WGS:
  SRR40646156 (Illumina HiSeq 2000, 10.0M pairs in all; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- RNA-seq:
  SRR40646132, SRR40646133 (Illumina NovaSeq 6000, 186.3M pairs in all; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- Compare with GCA_032173455.1 (Contig, na; the species' reference, another strain).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).

**Mcir**: *Mucor circinelloides* (Mucoromycetes; group A). Isolate CBS 394.68,PS15-, SAMN44061332. Genome 33.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.67 Gb (20x, mean read 18.1 kb), chemistry `NA`, median read Q13.4:
  SRR33652216 (MinION, 2025; same BioSample) in PRJNA1168935: [79] (published 2020, before the runs' release in 2025); also cited by [80]
- WGS:
  SRR33648463 (Illumina NovaSeq X Plus, 9.4M pairs in all; same BioSample) in PRJNA1168935: [79] (published 2020, before the runs' release in 2025); also cited by [80]
- RNA-seq:
  SRR33648415, SRR33648416 (Illumina NovaSeq X Plus, 69.7M pairs in all; same strain, another study) in PRJNA1170303: [80], [81]
- Compare with GCA_051295215.1 (Contig, strain=CBS 394.68; the reads' own BioSample).
- BUSCO `mucorales_odb12`; BRAKER3 with AUGUSTUS's `rhizopus_oryzae` (shares *Mucorineae*).
- Note: chemistry: median read Q13.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Pdis**: *Penicillium discolor* (Eurotiomycetes; group A). Isolate DTO 046-H8, SAMN52217121. Genome 33.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.06 Gb (32x, mean read 5.0 kb), chemistry `NA`, median read Q14.0:
  SRR35709155 (MinION, 2026; same BioSample) in PRJNA1337343: no paper found (searched by hand too)
- WGS:
  SRR35731028 (NextSeq 500, 12.0M pairs in all; same BioSample) in PRJNA1337343: no paper found (searched by hand too)
- RNA-seq:
  SRR35742862, SRR35742863 (NextSeq 2000, 32.0M pairs in all; same BioSample) in PRJNA1337343: no paper found (searched by hand too)
- Compare with GCA_057706505.1 (Contig, strain=DTO 046-H8; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**PithSpSM2023a**: *Pithoascus sp. SM-2023a* (Sordariomycetes; group A). Isolate CBS 149789, SAMN50286833. Genome 33.9 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 2.21 Gb (65x, mean read 4.8 kb), chemistry `NA`, median read Q14.3:
  SRR34778783 (MinION, 2025; same BioSample) in PRJNA1298848: [82]
- WGS:
  SRR34778782 (Illumina NovaSeq 6000, 67.5M pairs in all; same BioSample) in PRJNA1298848: [82]
- RNA-seq:
  SRR34778779, SRR34778781 (Illumina MiSeq, 16.9M pairs in all; same BioSample) in PRJNA1298848: [82]
- Compare with GCA_052083585.1 (Chromosome, strain=CBS 149789; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).
- Note: chemistry: median read Q14.3: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### wr-10

WGS and RNA-seq; 6 species of 30.7 to 39.2 Mb; 23.7 GB to download. Hi-C libraries: none.

**Ceuc**: *Ceratocystis eucalypticola* (Sordariomycetes; group A). Isolate CMW 53160, SAMN63042604. Genome 30.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.24 Gb (171x, mean read 7.3 kb), chemistry `r9`, median read Q9.4:
  SRR40646150 (MinION, 2026; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- WGS:
  SRR40646151 (Illumina HiSeq 2500, 2.1M pairs in all; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- RNA-seq:
  SRR40646138, SRR40646139 (Illumina NovaSeq 6000, 165.3M pairs in all; same BioSample) in PRJNA1526444: no paper found (searched by hand too)
- Compare with GCA_001513815.1 (Scaffold, strain=CMW9998; the species' reference, another strain).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).

**Hcap**: *Histoplasma capsulatum* (Eurotiomycetes; group A). Isolate G186AR, SAMN17004902. Genome 33.0 Mb (median of assemblies), 6 chromosomes; genetic code 1.

- Nanopore, 13.69 Gb (415x, mean read 2.1 kb), chemistry `r9`, median read Q12.5:
  SRR13218825 (GridION, 2021; same BioSample) in PRJNA682644: [83], [84]
- WGS:
  SRR13508697 (Illumina HiSeq 2000, 22.1M pairs in all; same BioSample) in PRJNA682644: [83], [84]
- RNA-seq:
  SRR2015220, SRR2015221 (Illumina HiSeq 2000, 30.3M pairs in all; same strain, another study) in PRJNA283426: [85]
- Compare with GCA_017355575.1 (Complete Genome, strain=G186AR; the reads' own BioSample).
- BUSCO `ajellomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `histoplasma_capsulatum` (shares *Histoplasma capsulatum*).

**Mind**: *Macrocybe indica* (Agaricomycetes; group A). Isolate APK2, SAMN32902061. Genome 33.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.77 Gb (141x, mean read 13.3 kb), chemistry `r9`, median read Q11.2:
  SRR23234617 (PromethION, 2023; same BioSample) in PRJNA927116: no paper found (searched by hand too)
- WGS:
  SRR23231755 (Illumina NovaSeq 6000, 14.4M pairs in all; same BioSample) in PRJNA927116: no paper found (searched by hand too)
- RNA-seq:
  SRR23238088, SRR23238089 (Illumina NovaSeq 6000, 43.9M pairs in all; same BioSample) in PRJNA927116: no paper found (searched by hand too)
- Compare with GCA_030407095.1 (Contig, strain=APK2; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricales*).
- Note: its data are described by a dataset record, not a paper: https://doi.org/10.6084/m9.figshare.25090865 (also in USDA's Ag Data Commons).

**MortSpNG0101**: *Mortierella sp. NG01-01* (Mortierellomycetes; group B). Isolate NG01-01, SAMN23170031. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 6.06 Gb (155x, mean read 10.8 kb), chemistry `r9`, median read Q12.5:
  SRR16961899 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961901 (Illumina HiSeq 2500, 13.1M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961900 (Illumina HiSeq 2500, 10.1M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species.

**Pbig**: *Plenodomus biglobosus* (Dothideomycetes; group A). Isolate CA1, SAMN15952996. Genome 33.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.71 Gb (80x, mean read 2.4 kb), chemistry `r9`, median read Q10.8:
  SRR15458558 (MinION, 2022; same BioSample) in PRJNA660251: [87]
- WGS:
  SRR15210630 (Illumina HiSeq 2500, 32.6M pairs in all; same BioSample) in PRJNA660251: [87]
- RNA-seq:
  SRR15442973 (Illumina HiSeq 2500, 22.8M pairs in all; same BioSample) in PRJNA660251: [87]
- Compare with GCA_022343325.1 (Contig, strain=CA1; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pvit**: *Penicillium viticola* (Eurotiomycetes; group A and B). Isolate JCM17636, SAMD01962836. Genome 32.0 Mb (genus median); genetic code 1.

- Nanopore, 4.68 Gb (146x, mean read 8.9 kb), chemistry `r10`, median read Q18.6:
  DRR1092414 (MinION, 2026; same BioSample) in PRJDB45346: no paper found (searched by hand too)
- WGS:
  DRR1092413 (Illumina NovaSeq X Plus, 27.3M pairs in all; same BioSample) in PRJDB45346: no paper found (searched by hand too)
- RNA-seq:
  DRR1092415 (Illumina NovaSeq X Plus, 26.0M pairs in all; same BioSample) in PRJDB45346: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: genome size the genus' median: no assembly of the species.

### wr-11

WGS and RNA-seq; 6 species of 34.3 to 39.2 Mb; 23.1 GB to download. Hi-C libraries: none.

**Apuu**: *Aspergillus puulaauensis* (Eurotiomycetes; group A). Isolate MK2, SAMD00269938. Genome 34.3 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 5.82 Gb (170x, mean read 7.1 kb), chemistry `r9`, median read Q12.8:
  DRR262022 (MinION, 2021; same BioSample) in PRJDB10980: [88]
- WGS:
  DRR262021 (Illumina NovaSeq 6000, 18.7M pairs in all; same BioSample) in PRJDB10980: [88]
- RNA-seq:
  DRR266546 (Illumina NovaSeq 6000, 21.5M pairs in all; same BioSample) in PRJDB10980: [88]
- Compare with GCA_016861865.1 (Complete Genome, strain=MK2; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillus*).

**Bory**: *Bipolaris oryzae* (Dothideomycetes; group A). Isolate Bo-1, SAMN38975221. Genome 34.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.86 Gb (227x, mean read 20.1 kb), chemistry `r9`, median read Q11.3:
  SRR27467475 (PromethION, 2024; same BioSample) in PRJNA1054994: [89]
- WGS:
  SRR27467476 (DNBSEQ-T7, 22.1M pairs in all; same BioSample) in PRJNA1054994: [89]
- RNA-seq:
  SRR27322759 (DNBSEQ-T7, 25.4M pairs in all; same BioSample) in PRJNA1054994: [89]
- Compare with GCA_037177745.1 (Contig, strain=Bo-1; the reads' own BioSample).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Fpse**: *Fusarium pseudograminearum* (Sordariomycetes; group A). Isolate Fp22-2, SAMN30428581. Genome 36.9 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 13.70 Gb (372x, mean read 12.5 kb), chemistry `r9`, median read Q11.2:
  SRR21159762 (PromethION, 2022; same BioSample) in PRJNA871792: [90]
- WGS:
  SRR22266401 (Illumina NovaSeq 6000, 15.9M pairs in all; same BioSample) in PRJNA871792: [90]
- RNA-seq:
  SRR39107734, SRR39107735 (Illumina NovaSeq 6000, 72.9M pairs in all; same strain, another study) in PRJNA1477465: [91]
- Compare with GCA_024752415.1 (Chromosome, strain=Fp22-2; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium sambucinum species complex*).

**MortSpNG0110**: *Mortierella sp. NG01-10* (Mortierellomycetes; group B). Isolate NG01-10, SAMN23170035. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 5.83 Gb (149x, mean read 11.3 kb), chemistry `r9`, median read Q12.8:
  SRR16961915 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961898 (Illumina HiSeq 2500, 13.3M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961916 (Illumina HiSeq 2500, 8.0M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species.

**Pllin**: *Plenodomus lingam* (Dothideomycetes; group A). Isolate CAN1, SAMN15948182. Genome 37.0 Mb (median of assemblies), 19 chromosomes; genetic code 1.

- Nanopore, 3.56 Gb (96x, mean read 2.8 kb), chemistry `r9`, median read Q13.0:
  SRR15458599 (MinION, 2022; same BioSample) in PRJNA660251: [87]
- WGS:
  SRR15210628 (Illumina HiSeq 2500, 32.4M pairs in all; same BioSample) in PRJNA660251: [87]
- RNA-seq:
  SRR15443084 (Illumina HiSeq 2500, 22.0M pairs in all; same BioSample) in PRJNA660251: [87]
- Compare with GCA_022343315.1 (Scaffold, strain=CAN1; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Svir**: *Stereocaulon virgatum* (Lecanoromycetes; group A). Isolate Mercado 3170, SAMN41711117. Genome 34.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.50 Gb (274x, mean read 7.3 kb), chemistry `r9`, median read Q10.6:
  SRR29311961 (MinION, 2024; same BioSample) in PRJNA1119491: [92]
- WGS:
  SRR29311960 (Illumina NovaSeq 6000, 1.5M pairs in all; same BioSample) in PRJNA1119491: [92]
- RNA-seq:
  SRR29311959 (Illumina NovaSeq 6000, 150.9M pairs in all; same BioSample) in PRJNA1119491: [92]
- Compare with GCA_042464655.1 (Contig, strain=Mercado 3170; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: a lichen-forming fungus: a thallus' DNA holds its photobiont's and bacteria's.

### wr-12

WGS and RNA-seq; 6 species of 37.7 to 39.2 Mb; 25.1 GB to download. Hi-C libraries: none.

**Afla**: *Aspergillus flavus* (Eurotiomycetes; group A). Isolate NRRL 3357,Strain obtained from the laboratory culture collection of Nancy Keller, University of Wisconsin, Madison, SAMN15156767. Genome 37.7 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 8.41 Gb (223x, mean read 3.3 kb), chemistry `r9`, median read Q8.6:
  SRR11942595 (MinION, 2020; same BioSample) in PRJNA637788: [93], [94]
- WGS:
  SRR11942597 (Illumina HiSeq 4000, 276.6M pairs in all; same BioSample) in PRJNA637788: [93], [94]
- RNA-seq:
  SRR30253762, SRR30253763 (Illumina HiSeq 2500, 92.6M pairs in all; same strain, another study) in PRJNA1148494: [95]
- Compare with GCA_009017415.1 (Complete Genome, strain=NRRL 3357; the same strain).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Ccin**: *Coprinopsis cinerea* (Agaricomycetes; group A). Isolate A43mut B43mut pab1-1 #326, SAMN12818551. Genome 38.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.97 Gb (233x, mean read 13.4 kb), chemistry `r9`, median read Q12.3:
  SRR11117170 (MinION, 2021; same BioSample) in PRJNA573619: [96]; also cited by [97]
- WGS:
  SRR10162428 (Illumina HiSeq 4000, 4.6M pairs in all; same BioSample) in PRJNA573619: [96]; also cited by [97]
- RNA-seq:
  SRR10162447, SRR10162448 (Illumina HiSeq 4000, 29.8M pairs in all; same strain, another study) in PRJNA573620: [97]
- Compare with GCA_016772295.1 (Contig, strain=A43mut B43mut pab1-1 #326; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Coprinopsis cinerea*).

**Fven**: *Fusarium venenatum* (Sordariomycetes; group A). Isolate A3/5, SAMN44582894. Genome 37.8 Mb (median of assemblies), 5 chromosomes; genetic code 1.

- Nanopore, 1.89 Gb (50x, mean read 8.4 kb), chemistry `r9`, median read Q7.8:
  SRR31240481 (GridION, 2025; same BioSample) in PRJNA1151243: [98]; also cited by [99]
- WGS:
  SRR31240480 (Illumina MiSeq, 5.6M pairs in all; same BioSample) in PRJNA1151243: [98]; also cited by [99]
- RNA-seq:
  SRR31240459, SRR31240460 (Illumina HiSeq 4000, 37.4M pairs in all; same BioSample) in PRJNA1151243: [98]; also cited by [99]
- Compare with GCA_900007375.1 (Chromosome, strain=A3/5; the same strain).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium sambucinum species complex*).

**MortSpBG0511**: *Mortierella sp. BG05-11* (Mortierellomycetes; group B). Isolate BG05-11, SAMN23170027. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 6.63 Gb (169x, mean read 11.8 kb), chemistry `r9`, median read Q12.1:
  SRR16961902 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961904 (Illumina HiSeq 2500, 13.4M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961903 (Illumina HiSeq 2500, 9.2M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species.

**Plin**: *Plenodomus lindquistii* (Dothideomycetes; group A). Isolate US01, SAMN30451223. Genome 38.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.08 Gb (158x, mean read 19.2 kb), chemistry `r9`, median read Q10.9:
  SRR21195662 (MinION, 2022; same BioSample) in PRJNA872321: [100]
- WGS:
  SRR21195664 (Illumina NovaSeq 6000, 27.7M pairs in all; same BioSample) in PRJNA872321: [100]
- RNA-seq:
  SRR21274815 (Illumina NovaSeq 6000, 7.2M pairs in all; same BioSample) in PRJNA872321: [100]
- Compare with GCA_025504975.1 (Contig, strain=US01; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pvag**: *Phlyctema vagabunda* (Leotiomycetes; group A). Isolate 19-DSS-EL-015, SAMN41579680. Genome 38.2 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 8.02 Gb (210x, mean read 7.5 kb), chemistry `r9`, median read Q11.8:
  SRR32136518 (PromethION, 2025; same BioSample) in PRJNA1117780: [101]
- WGS:
  SRR32136519 (Illumina MiSeq, 1.6M pairs in all; same BioSample) in PRJNA1117780: [101]
- RNA-seq:
  SRR32136517 (Illumina NovaSeq 6000, 7.0M pairs in all; same BioSample) in PRJNA1117780: [101]
- Compare with GCA_045999785.1 (Chromosome, strain=19-DSS-EL-015; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).

### wr-13

WGS and RNA-seq; 5 species of 35.7 to 40.1 Mb; 21.6 GB to download. Hi-C libraries: none.

**Anig**: *Aspergillus niger* (Eurotiomycetes; group A). Isolate ATCC 1015, SAMN54575164. Genome 35.7 Mb (median of assemblies), 8 chromosomes; genetic code 1.

- Nanopore, 2.53 Gb (71x, mean read 4.9 kb), chemistry `r10`, median read Q20.3:
  SRR36864154 (PromethION, 2026; same BioSample) in PRJNA1401865: [102]
- WGS:
  SRR36864153 (NextSeq 500, 28.5M pairs in all; same BioSample) in PRJNA1401865: [102]
- RNA-seq:
  SRR32510514, SRR32510515 (Illumina NovaSeq 6000, 44.7M pairs in all; same strain, another study) in PRJNA1229437: [103]
- Compare with GCA_055697485.1 (Chromosome, strain=ATCC 1015; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Cjan**: *Cercospora janseana* (Dothideomycetes; group A). Isolate RL44, SAMN31501539. Genome 39.0 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 6.74 Gb (173x, mean read 4.0 kb), chemistry `r9`, median read Q9.9:
  SRR22077689 (MinION, 2022; same BioSample) in PRJNA895353: [104]
- WGS:
  SRR22077687 (Illumina HiSeq 2500, 7.1M pairs in all; same BioSample) in PRJNA895353: [104]
- RNA-seq:
  SRR22077688 (NextSeq 500, 11.0M pairs in all; same BioSample) in PRJNA895353: [104]
- Compare with GCA_026725115.1 (Chromosome, strain=RL44; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Lfin**: *Lepraria finkii* (Lecanoromycetes; group A). Isolate Grewe 0041, SAMN41720255. Genome 39.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.63 Gb (93x, mean read 3.8 kb), chemistry `r9`, median read Q8.8:
  SRR29319684 (MinION, 2024; same BioSample) in PRJNA1119491: [92]
- WGS:
  SRR29319683 (Illumina NovaSeq 6000, 20.9M pairs in all; same BioSample) in PRJNA1119491: [92]
- RNA-seq:
  SRR29319682 (Illumina NovaSeq 6000, 37.8M pairs in all; same BioSample) in PRJNA1119491: [92]
- Compare with GCA_042464665.1 (Contig, strain=Grewe 0041; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: a lichen-forming fungus: a thallus' DNA holds its photobiont's and bacteria's.

**MortSpBG0504**: *Mortierella sp. BG05-04* (Mortierellomycetes; group B). Isolate BG05-04, SAMN23170023. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 6.38 Gb (163x, mean read 11.6 kb), chemistry `NA`, median read Q13.4:
  SRR16961906 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961918 (Illumina HiSeq 2500, 14.0M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961917 (Illumina HiSeq 2500, 7.4M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species; chemistry: median read Q13.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Tsim**: *Trichoderma simmonsii* (Sordariomycetes; group A). Isolate GH-Sj1, SAMN15516371. Genome 40.1 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 8.50 Gb (212x, mean read 8.7 kb), chemistry `r9`, median read Q5.5:
  SRR14597877 (GridION, 2021; same BioSample) in PRJNA645793: [105]; also cited by [106]
- WGS:
  SRR14597879 (Illumina NovaSeq 6000, 24.9M pairs in all; same BioSample) in PRJNA645793: [105]; also cited by [106]
- RNA-seq:
  SRR14597880, SRR14597881 (Illumina NovaSeq 6000, 70.7M pairs in all; same study, same strain) in PRJNA645793: [105]; also cited by [106]
- Compare with GCA_019565615.1 (Complete Genome, strain=GH-Sj1; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### wr-14

WGS and RNA-seq; 5 species of 39.2 to 43.1 Mb; 23.6 GB to download. Hi-C libraries: none.

**Aaur**: *Arachnopeziza aurata* (Leotiomycetes; group A). Isolate CBS127674, SAMN42110425. Genome 43.1 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 10.57 Gb (245x, mean read 4.1 kb), chemistry `r9`, median read Q12.5:
  SRR30482969 (MinION, 2025; same BioSample) in PRJNA1128938: [107]
- WGS:
  SRR30482971 (Illumina NovaSeq 6000, 37.2M pairs in all; same BioSample) in PRJNA1128938: [107]
- RNA-seq:
  SRR30482965, SRR30482966 (Illumina NovaSeq 6000, 44.1M pairs in all; same BioSample) in PRJNA1128938: [107]
- Compare with GCA_051247085.1 (Complete Genome, strain=CBS127674; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).

**Epar**: *Entomortierella parvispora* (Mortierellomycetes; group A). Isolate E1425, SAMD00246355. Genome 41.8 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 16.60 Gb (397x, mean read 5.2 kb), chemistry `r9`, median read Q9.5:
  DRR244083 (GridION, 2021; same BioSample) in PRJDB10536: [108]
- WGS:
  DRR244082 (Illumina HiSeq 2500, 16.0M pairs in all; same BioSample) in PRJDB10536: [108]
- RNA-seq:
  DRR332958 (Illumina HiSeq 2500, 24.5M pairs in all; same BioSample) in PRJDB10536: [108]
- Compare with GCA_020891255.1 (Contig, strain=E1425; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).

**Fave**: *Fusarium avenaceum* (Sordariomycetes; group A). Isolate FaLH03,INRA874, SAMN42736934. Genome 42.0 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 2.27 Gb (54x, mean read 20.7 kb), chemistry `r9`, median read Q6.2:
  SRR29914805 (GridION, 2026; same BioSample) in PRJNA1138720: [109] (likely)
- WGS:
  SRR29914801 (Illumina HiSeq 4000, 16.6M pairs in all; same BioSample) in PRJNA1138720: [109] (likely)
- RNA-seq:
  SRR32238801, SRR32238802 (Illumina HiSeq 2500, 54.7M pairs in all; same strain, another study) in PRJNA1219543: no paper found (searched by hand too); related: [110]
- Compare with GCA_000769305.1 (Scaffold, strain=FaLH03; the same strain).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**MortSpSJ0107**: *Mortierella sp. SJ01-07* (Mortierellomycetes; group B). Isolate SJ01-07, SAMN23170047. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 9.16 Gb (234x, mean read 7.0 kb), chemistry `NA`, median read Q13.5:
  SRR16961905 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961908 (Illumina HiSeq 2500, 13.5M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961907 (Illumina HiSeq 2500, 9.4M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species; chemistry: median read Q13.5: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Pory**: *Pyricularia oryzae* (Sordariomycetes; group A). Isolate B71, SAMN06076154. Genome 41.0 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 12.62 Gb (308x, mean read 22.0 kb), chemistry `r9`, median read Q10.0:
  SRR12459119 (MinION, 2020; same BioSample) in PRJNA355407: [111]; also cited by [112]
- WGS:
  SRR6232156 (Illumina HiSeq 2500, 20.0M pairs in all; same BioSample) in PRJNA355407: [111]; also cited by [112]
- RNA-seq:
  SRR9126640 (Illumina MiniSeq, 11.6M pairs in all; same BioSample) in PRJNA355407: [111]; also cited by [112]
- Compare with GCA_004785725.2 (Chromosome, strain=B71; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `magnaporthe_grisea` (shares *Pyricularia*).

### wr-15

WGS and RNA-seq; 5 species of 39.2 to 51.6 Mb; 22.6 GB to download. Hi-C libraries: none.

**Aaru**: *Apiospora arundinis* (Sordariomycetes; group A). Isolate AAU 773, SAMN31343256. Genome 51.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.87 Gb (191x, mean read 38.4 kb), chemistry `r9`, median read Q7.9:
  SRR23048519 (MinION, 2024; same BioSample) in PRJNA891674: [113]; also cited by [114]
- WGS:
  SRR23062003 (Illumina HiSeq 2500, 9.4M pairs in all; same BioSample) in PRJNA891674: [113]; also cited by [114]
- RNA-seq:
  SRR21948715, SRR21948716 (Illumina HiSeq 4000, 19.0M pairs in all; same BioSample) in PRJNA891674: [113]; also cited by [114]
- Compare with GCA_039105305.1 (Contig, strain=AAU 773; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

**Bnep**: *Brunneochlamydosporium nepalense* (Sordariomycetes; group A). Isolate UFC021, SAMN52657707. Genome 43.5 Mb, 6 chromosomes; genetic code 1.

- Nanopore, 6.32 Gb (145x, mean read 9.5 kb), chemistry `NA`, median read Q13.1:
  SRR35782608 (PromethION, 2025; same BioSample) in PRJNA1344919: no paper found (searched by hand too)
- WGS:
  SRR35781779 (Illumina NovaSeq 6000, 17.9M pairs in all; same BioSample) in PRJNA1344919: no paper found (searched by hand too)
- RNA-seq:
  SRR41832286, SRR41832287 (Illumina NovaSeq X, 44.6M pairs in all; same BioSample) in PRJNA1563860: no paper found (searched by hand too)
- Compare with GCA_059058825.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Plectosphaerellaceae*).
- Note: chemistry: median read Q13.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Coll**: *Cyathus olla* (Agaricomycetes; group A). Isolate SUT01, SAMN40136088. Genome 45.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.15 Gb (136x, mean read 7.9 kb), chemistry `r9`, median read Q12.2:
  SRR28106977 (GridION, 2024; same BioSample) in PRJNA1080487: [115]
- WGS:
  SRR28092570 (Illumina HiScanSQ, 20.0M pairs in all; same BioSample) in PRJNA1080487: [115]
- RNA-seq:
  SRR28106886 (Illumina NovaSeq 6000, 12.4M pairs in all; same BioSample) in PRJNA1080487: [115]
- Compare with GCA_036940585.1 (Scaffold, strain=FLAS-F-66505; the species' reference, another strain).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

**MortSpSJ0101**: *Mortierella sp. SJ01-01* (Mortierellomycetes; group B). Isolate SJ01-01, SAMN23170043. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 3.42 Gb (87x, mean read 10.9 kb), chemistry `r9`, median read Q4.5:
  SRR16961909 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961911 (Illumina HiSeq 2500, 13.4M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961910 (Illumina HiSeq 2500, 9.2M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species.

**Msul**: *Myriosclerotinia sulcatula* (Leotiomycetes; group A). Isolate MySu01, SAMEA6601874. Genome 43.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.98 Gb (92x, mean read 7.4 kb), chemistry `r9`, median read Q9.8:
  ERR3971505 (GridION, 2020; same BioSample) in PRJEB36718: [116]
- WGS:
  ERR3971501 (Illumina HiSeq 4000, 22.6M pairs in all; same BioSample) in PRJEB36718: [116]
- RNA-seq:
  ERR3971503 (Illumina HiSeq 4000, 27.9M pairs in all; same BioSample) in PRJEB36718: [116]
- Compare with GCA_902810775.2 (Contig, na; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Sclerotiniaceae*).

### wr-16

WGS and RNA-seq; 5 species of 39.2 to 74.5 Mb; 28.2 GB to download. Hi-C libraries: none.

**AlteSpsectUndi**: *Alternaria sp. 'sect. Undifilum'* (Dothideomycetes; group A). Isolate W740-01, SAMN23001039. Genome 74.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.09 Gb (135x, mean read 13.0 kb), chemistry `r9`, median read Q6.8:
  SRR16888500 (PromethION, 2022; same BioSample) in PRJNA776965: [117]
- WGS:
  SRR16914355 (Illumina NovaSeq 6000, 14.7M pairs in all; same BioSample) in PRJNA776965: [117]
- RNA-seq:
  SRR16888499 (Illumina NovaSeq 6000, 31.3M pairs in all; same BioSample) in PRJNA776965: [117]
- Compare with GCA_024321975.1 (Contig, strain=W740-01; the reads' own BioSample).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Csco**: *Colletotrichum scovillei* (Sordariomycetes; group A). Isolate TJNH1, SAMN14073982. Genome 51.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 19.00 Gb (367x, mean read 12.0 kb), chemistry `r9`, median read Q9.2:
  SRR11060983 (PromethION, 2021; same BioSample) in PRJNA605574: [118]
- WGS:
  SRR11091834 (Illumina NovaSeq 6000, 15.2M pairs in all; same BioSample) in PRJNA605574: [118]
- RNA-seq:
  SRR12362003 (Illumina NovaSeq 6000, 24.0M pairs in all; same study, same strain) in PRJNA605574: [118]
- Compare with GCA_011075155.1 (Contig, strain=TJNH1; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).

**Ffal**: *Fusarium falciforme* (Sordariomycetes; group A). Isolate Progeny4, SAMN51757459. Genome 53.6 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 11.89 Gb (222x, mean read 12.5 kb), chemistry `r9`, median read Q10.6:
  SRR35559994 (MinION, 2025; same BioSample) in PRJNA1332687: no paper found (searched by hand too)
- WGS:
  SRR35559995 (Illumina NovaSeq X Plus, 16.0M pairs in all; same BioSample) in PRJNA1332687: no paper found (searched by hand too)
- RNA-seq:
  SRR35559988, SRR35559989 (Illumina NovaSeq X Plus, 72.8M pairs in all; same BioSample) in PRJNA1332687: no paper found (searched by hand too)
- Compare with GCA_054370115.1 (Contig, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**MortSpNG0112**: *Mortierella sp. NG01-12* (Mortierellomycetes; group B). Isolate NG01-12, SAMN23170039. Genome 39.2 Mb (genus median); genetic code 1.

- Nanopore, 13.97 Gb (356x, mean read 15.1 kb), chemistry `r9`, median read Q10.4:
  SRR16961912 (GridION, 2023; same BioSample) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- WGS:
  SRR16961914 (Illumina HiSeq 2500, 12.9M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- RNA-seq:
  SRR16961913 (Illumina HiSeq 2500, 9.1M pairs in all; same study, same strain) in PRJNA778874: [86] (likely) (published 2021, before the runs' release in 2023)
- No assembly of the species in NCBI to compare with.
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: wgs from same study; genome size the genus' median: no assembly of the species.

**Pmay**: *Phyllachora maydis* (Sordariomycetes; group A). Isolate PM02, SAMN32935139. Genome 55.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 42.45 Gb (771x, mean read 4.8 kb), chemistry `r9`, median read Q10.3:
  SRR23276096 (PromethION, 2023; same BioSample) in PRJNA928553: [119]
- WGS:
  SRR23276097 (Illumina NovaSeq 6000, 259.6M pairs in all; same BioSample) in PRJNA928553: [119]
- RNA-seq:
  SRR23276095, SRR30189666 (Illumina NovaSeq 6000, 709.2M pairs in all; same study, same strain) in PRJNA928553: [119]
- Compare with GCA_029339225.1 (Scaffold, strain=PM02; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

### w-01

WGS; 5 species of 8.2 to 9.5 Mb; 3.7 GB to download. Hi-C libraries: none.

**Huva**: *Hanseniaspora uvarum* (Saccharomycetes; group A). Isolate AWRI5759_A6, SAMN47541970. Genome 8.9 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 1.59 Gb (180x, mean read 12.3 kb), chemistry `r9`, median read Q11.5:
  SRR32873940 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32873908 (Illumina NovaSeq 6000, 4.0M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947715.1 (Complete Genome, strain=AWRI5759_A6; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Mpsi**: *Malassezia psittaci* (Malasseziomycetes; group A). Isolate CBS 14136, SAMN27921015. Genome 8.2 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.96 Gb (239x, mean read 3.3 kb), chemistry `r9`, median read Q12.0:
  SRR23301789 (GridION, 2023; same BioSample) in PRJNA832769: [121]
- WGS:
  SRR23301790 (Illumina HiSeq 2500, 6.9M pairs in all; same BioSample) in PRJNA832769: [121]
- Compare with GCA_029542765.1 (Complete Genome, strain=CBS 14136; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Opol**: *Ogataea polymorpha* (Pichiomycetes; group A). Isolate CBS 4732, SAMN15738545. Genome 8.9 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 0.59 Gb (66x, mean read 4.9 kb), chemistry `r9`, median read Q9.4:
  SRR12403034 (MinION, 2021; same BioSample) in PRJNA655503: [122]
- WGS:
  SRR12403033 (Illumina iSeq 100, 0.9M pairs in all; same BioSample) in PRJNA655503: [122]
- Compare with GCA_017161175.1 (Complete Genome, strain=CBS 4732; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Tdel**: *Torulaspora delbrueckii* (Saccharomycetes; group A). Isolate NCYC 2629, SAMN55901274. Genome 9.2 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 6.36 Gb (689x, mean read 7.4 kb), chemistry `r10`, median read Q30.6:
  SRR37344458 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344474 (Illumina NovaSeq 6000, 0.7M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_000243375.1 (Chromosome, strain=type strain:CBS 1146; the species' reference, another strain).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Wich**: *Wallemia ichthyophaga* (Wallemiomycetes; group A). Isolate EXF-994, SAMEA122093283. Genome 9.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.38 Gb (250x, mean read 6.8 kb), chemistry `r10`, median read Q22.2:
  ERR16979024 (PromethION, 2026; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- WGS:
  ERR16979399 (Illumina NovaSeq X, 56.7M pairs in all; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- Compare with GCA_982436685.1 (Contig, strain=EXF-994; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

### w-02

WGS; 5 species of 7.8 to 9.7 Mb; 4 GB to download. Hi-C libraries: none.

**Hmol**: *Hanseniaspora mollemarum* (Saccharomycetes; group A). Isolate CBS 18055, SAMN35525829. Genome 9.2 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.04 Gb (113x, mean read 11.0 kb), chemistry `r9`, median read Q12.8:
  SRR28178321 (MinION, 2024; same BioSample) in PRJNA977567: [123]
- WGS:
  SRR28178320 (Illumina NovaSeq 6000, 9.4M pairs in all; same BioSample) in PRJNA977567: [123]
- Compare with GCA_042466605.1 (Complete Genome, strain=CBS 18055; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Kpas**: *Komagataella pastoris* (Pichiomycetes; group A). Isolate Phaff 60-58, SAMN40298381. Genome 9.6 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 1.61 Gb (168x, mean read 6.6 kb), chemistry `r9`, median read Q11.7:
  SRR30868135 (MinION, 2024; same BioSample) in PRJNA607328: [124] (published 2020, before the runs' release in 2024)
- WGS:
  SRR28257197 (Illumina MiSeq, 2.1M pairs in all; same BioSample) in PRJNA607328: [124] (published 2020, before the runs' release in 2024)
- Compare with GCA_040938455.1 (Chromosome, strain=Phaff 60-58; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Mequ**: *Malassezia equina* (Malasseziomycetes; group A). Isolate CBS 12830, SAMN31104539. Genome 7.8 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 3.30 Gb (424x, mean read 1.9 kb), chemistry `r9`, median read Q9.5:
  SRR23686605 (PromethION, 2023; same BioSample) in PRJNA885787: [121]
- WGS:
  SRR23686606 (Illumina MiSeq, 3.3M pairs in all; same BioSample) in PRJNA885787: [121]
- Compare with GCA_029542865.1 (Complete Genome, strain=CBS 12830; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Tglo**: *Torulaspora globosa* (Saccharomycetes; group A). Isolate NCYC 820, SAMN55901275. Genome 9.3 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 7.87 Gb (848x, mean read 3.7 kb), chemistry `r10`, median read Q28.4:
  SRR37344457 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344463 (Illumina NovaSeq 6000, 5.1M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_014133895.1 (Complete Genome, strain=CBS764; the species' reference, another strain).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Wmel**: *Wallemia mellicola* (Wallemiomycetes; group A). Isolate EXF-956, SAMEA122093284. Genome 9.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.45 Gb (252x, mean read 8.6 kb), chemistry `r10`, median read Q21.0:
  ERR16978940 (PromethION, 2026; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- WGS:
  ERR16979146 (Illumina NovaSeq X, 38.2M pairs in all; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- Compare with GCA_982436725.1 (Contig, strain=EXF-956; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

### w-03

WGS; 5 species of 9.3 to 10.4 Mb; 4.2 GB to download. Hi-C libraries: none.

**Bnan**: *Brettanomyces nanus* (Pichiomycetes; group A). Isolate CBS 1945, SAMN12257692. Genome 10.1 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 1.01 Gb (99x, mean read 17.9 kb), chemistry `r9`, median read Q11.0:
  SRR9690733, SRR9690734 (MinION, 2019; same BioSample) in PRJNA554210: [31]
- WGS:
  SRR9904124 (Illumina MiSeq, 6.5M pairs in all; same BioSample) in PRJNA554210: [31]
- Compare with GCA_011074865.2 (Complete Genome, strain=CBS 1945; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Hmen**: *Hanseniaspora menglaensis* (Saccharomycetes; group A). Isolate CBS 16921, SAMN33984795. Genome 9.5 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.67 Gb (280x, mean read 12.5 kb), chemistry `NA`, median read Q14.0:
  SRR24099572 (MinION, 2024; same BioSample) in PRJNA950348: [125]
- WGS:
  SRR24099575 (Illumina HiSeq 4000, 6.4M pairs in all; same BioSample) in PRJNA950348: [125]
- Compare with GCA_040256855.1 (Complete Genome, strain=CBS 16921; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**MalaSpCBS17886**: *Malassezia sp. CBS 17886* (Malasseziomycetes; group A). Isolate CBS 17886, SAMN33571799. Genome 9.3 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 5.73 Gb (615x, mean read 1.3 kb), chemistry `r9`, median read Q11.5:
  SRR23802469 (PromethION, 2023; same BioSample) in PRJNA940493: [121]
- WGS:
  SRR23802470 (Illumina NovaSeq 6000, 82.3M pairs in all; same BioSample) in PRJNA940493: [121]
- Compare with GCA_029542825.1 (Complete Genome, strain=CBS 17886; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Mcar**: *Meyerozyma caribbica* (Pichiomycetes; group A). Isolate CBS 9966, SAMN55901282. Genome 10.4 Mb (median of assemblies); genetic code 12.

- Nanopore, 7.82 Gb (753x, mean read 7.8 kb), chemistry `r10`, median read Q26.6:
  SRR37344450 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344484 (Illumina NovaSeq 6000, 4.5M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_023623325.1 (Scaffold, strain=PYS2905; the species' reference, another strain).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_guilliermondii` (shares *Meyerozyma*).

**Zrou**: *Zygosaccharomyces rouxii* (Saccharomycetes; group A). Isolate NCYC 568 (CBS 732), SAMN55901276. Genome 9.8 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 4.69 Gb (480x, mean read 9.8 kb), chemistry `r10`, median read Q30.5:
  SRR37344456 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344452 (Illumina NovaSeq 6000, 0.4M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_000026365.1 (Chromosome, strain=CBS 732; the species' reference, another strain).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

### w-04

WGS; 5 species of 8 to 10.8 Mb; 4.6 GB to download. Hi-C libraries: none.

**Hopu**: *Hanseniaspora opuntiae* (Saccharomycetes; group A). Isolate AWRI5769_E9, SAMN47541956. Genome 8.9 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.72 Gb (306x, mean read 13.1 kb), chemistry `r9`, median read Q10.5:
  SRR32873936 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32874010 (Illumina NovaSeq 6000, 11.2M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947625.1 (Complete Genome, strain=AWRI5769_E9; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Mbra**: *Malassezia brasiliensis* (Malasseziomycetes; group A). Isolate CBS 14135, SAMN27921014. Genome 8.0 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 1.90 Gb (238x, mean read 2.5 kb), chemistry `r9`, median read Q10.5:
  SRR23301804 (GridION, 2023; same BioSample) in PRJNA832768: [121]
- WGS:
  SRR23301805 (Illumina HiSeq 2500, 18.4M pairs in all; same BioSample) in PRJNA832768: [121]
- Compare with GCA_029542985.1 (Complete Genome, strain=CBS 14135; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Pkud**: *Pichia kudriavzevii* (Pichiomycetes; group A). Isolate no strain given, SAMEA112155427. Genome 10.8 Mb, 5 chromosomes; genetic code 1.

- Nanopore, 2.85 Gb (264x, mean read 11.7 kb), chemistry `r9`, median read Q12.0:
  ERR10982919 (MinION, 2025; same BioSample) in PRJEB57751: no paper found (searched by hand too)
- WGS:
  ERR10982923 (Illumina NovaSeq 6000, 29.1M pairs in all; same BioSample) in PRJEB57751: no paper found (searched by hand too)
- Compare with GCA_949610675.1 (Contig, na; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Tque**: *Torulaspora quercuum* (Saccharomycetes; group A). Isolate UCD657, SAMEA110666423. Genome 10.3 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.53 Gb (148x, mean read 5.3 kb), chemistry `r9`, median read Q11.5:
  ERR10089557 (MinION, 2022; same BioSample) in PRJEB55421: [126]
- WGS:
  ERR10089556 (DNBSEQ-G400, 12.2M pairs in all; same BioSample) in PRJEB55421: [126]
- Compare with GCA_946403475.1 (Complete Genome, strain=UCD657; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Yjar**: *Yamadazyma jaroonii* (Pichiomycetes; group A). Isolate CBS 10790, SAMN55901278. Genome 10.8 Mb (median of assemblies); genetic code 12.

- Nanopore, 12.24 Gb (1137x, mean read 6.8 kb), chemistry `r10`, median read Q31.5:
  SRR37344455 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344444 (Illumina NovaSeq 6000, 1.2M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_943733655.1 (Scaffold, strain=CLIB 1444; the species' reference, another strain).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

### w-05

WGS; 5 species of 7.3 to 11 Mb; 4.1 GB to download. Hi-C libraries: none.

**Hgui**: *Hanseniaspora guilliermondii* (Saccharomycetes; group A). Isolate AWRI5769_F8, SAMN47541924. Genome 9.3 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.62 Gb (281x, mean read 10.7 kb), chemistry `r9`, median read Q12.4:
  SRR32873933 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32873970 (Illumina NovaSeq 6000, 5.4M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947605.1 (Complete Genome, strain=AWRI5769_F8; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Kmar**: *Kluyveromyces marxianus* (Saccharomycetes; group A). Isolate 100656-19, SAMEA5854152. Genome 10.9 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.09 Gb (100x, mean read 8.4 kb), chemistry `r9`, median read Q10.7:
  ERR3489184 (MinION, 2019; same BioSample) in PRJEB33886: [127]; also cited by [128]
- WGS:
  ERR3470705 (NextSeq 500, 5.1M pairs in all; same BioSample) in PRJEB33886: [127]; also cited by [128]
- Compare with GCA_902364165.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `kluyveromyces_lactis` (shares *Kluyveromyces*).

**Lathe**: *Lachancea thermotolerans* (Saccharomycetes; group A). Isolate L-84, SAMN50782972. Genome 10.4 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 0.26 Gb (25x, mean read 4.6 kb), chemistry `NA`, median read Q13.3:
  SRR35184348 (MinION, 2025; same BioSample) in PRJNA1019646: [129], [130]
- WGS:
  SRR35184349 (Illumina MiSeq, 1.4M pairs in all; same BioSample) in PRJNA1019646: [129], [130]
- Compare with GCA_053525315.1 (Complete Genome, strain=L-84; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).
- Note: chemistry: median read Q13.3: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Maru**: *Malassezia arunalokei* (Malasseziomycetes; group A). Isolate CBS 13387, SAMN20594900. Genome 7.3 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 1.39 Gb (189x, mean read 1.6 kb), chemistry `r9`, median read Q12.3:
  SRR23686993 (MinION, 2023; same BioSample) in PRJNA752394: [121]
- WGS:
  SRR23686994 (Illumina NovaSeq 6000, 84.1M pairs in all; same BioSample) in PRJNA752394: [121]
- Compare with GCA_029542905.1 (Complete Genome, strain=CBS 13387; the reads' own BioSample).
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginomycotina*).

**Zflo**: *Zygotorulaspora florentina* (Saccharomycetes; group A). Isolate NCYC 4520,Y3, SAMN51786063. Genome 11.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.69 Gb (244x, mean read 8.0 kb), chemistry `r10`, median read Q23.7:
  SRR35567477 (MinION, 2025; same BioSample) in PRJNA1333318: [131]
- WGS:
  SRR35567478 (NextSeq 500, 5.8M pairs in all; same BioSample) in PRJNA1333318: [131]
- Compare with GCA_055471675.1 (Contig, strain=NCYC 4520; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

### w-06

WGS; 5 species of 11.1 to 11.3 Mb; 4.5 GB to download. Hi-C libraries: none.

**BarnSpNCYC4493**: *Barnettozyma sp. NCYC 4493* (Saccharomycetes; group A). Isolate no strain given, SAMEA122790019. Genome 11.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.20 Gb (18x, mean read 4.5 kb), chemistry `r10`, median read Q19.9:
  ERR17587779 (PromethION, 2026; same BioSample) in PRJEB114506: [132]
- WGS:
  ERR17373641 (NextSeq 2000, 3.6M pairs in all; same BioSample) in PRJEB114506: [132]
- Compare with GCA_987087495.1 (Contig, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Bnaa**: *Brettanomyces naardenensis* (Pichiomycetes; group A). Isolate CBS 6042, SAMN12257689. Genome 11.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.50 Gb (44x, mean read 5.9 kb), chemistry `r9`, median read Q9.0:
  SRR9914350 (MinION, 2019; same BioSample) in PRJNA554210: [31]
- WGS:
  SRR9680018 (Illumina MiSeq, 5.4M pairs in all; same BioSample) in PRJNA554210: [31]
- Compare with GCA_011074775.1 (Contig, strain=CBS 6042; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**DebaSpJAC2022a**: *Debaryomycetaceae sp. JAC-2022a* (Pichiomycetes; group A). Isolate SDSM-11251829, SAMN25995347. Genome 11.1 Mb, 8 chromosomes; genetic code 12.

- Nanopore, 0.81 Gb (73x, mean read 3.9 kb), chemistry `r9`, median read Q5.2:
  SRR36637330 (MinION, 2026; same BioSample) in PRJNA807518: no paper found (searched by hand too)
- WGS:
  SRR36637331 (Illumina NovaSeq 6000, 4.0M pairs in all; same BioSample) in PRJNA807518: no paper found (searched by hand too)
- Compare with GCA_032598715.1 (Complete Genome, strain=SDSM-11251829; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Hval**: *Hanseniaspora valbyensis* (Saccharomycetes; group A). Isolate AWRI5764_G3, SAMN47542050. Genome 11.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.16 Gb (193x, mean read 11.6 kb), chemistry `r9`, median read Q10.1:
  SRR32873927 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32873988 (Illumina NovaSeq 6000, 4.1M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947565.1 (Contig, strain=AWRI5764_G3; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Wvar**: *Williopsis vartiovaarae* (Saccharomycetes; group A). Isolate no strain given, SAMEA103900060. Genome 11.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.41 Gb (214x, mean read 8.0 kb), chemistry `r9`, median read Q7.3:
  ERR1877970 (MinION, 2017; same BioSample) in PRJEB19912: [133]
- WGS:
  ERR2600397 (Illumina HiSeq 2500, 9.2M pairs in all; same BioSample) in PRJEB19912: [133]
- Compare with GCA_900465365.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

### w-07

WGS; 5 species of 11.3 to 11.9 Mb; 4.9 GB to download. Hi-C libraries: none.

**Hosm**: *Hanseniaspora osmophila* (Saccharomycetes; group A). Isolate AWRI865, SAMN47541964. Genome 11.4 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.64 Gb (231x, mean read 7.1 kb), chemistry `r9`, median read Q11.2:
  SRR32873921 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32873915 (Illumina NovaSeq 6000, 5.1M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947655.1 (Complete Genome, strain=AWRI865; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Icor**: *Insectozyma corydali* (Pichiomycetes; group A). Isolate NRRL Y-27910, SAMEA123311178. Genome 11.5 Mb, 8 chromosomes; genetic code 12.

- Nanopore, 10.63 Gb (924x, mean read 6.1 kb), chemistry `r10`, median read Q18.2:
  ERR17716727 (MinION, 2026; same BioSample) in PRJEB123708: [134]
- WGS:
  ERR17716729 (Illumina NovaSeq 6000, 38.0M pairs in all; same BioSample) in PRJEB123708: [134]
- Compare with GCA_987538045.1 (Complete Genome, strain=NRRL Y-27910; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Kcap**: *Kuraishia capsulata* (Pichiomycetes; group A). Isolate NCYC 498, SAMN55901281. Genome 11.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.31 Gb (379x, mean read 6.4 kb), chemistry `r10`, median read Q24.3:
  SRR37344451 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344441 (Illumina NovaSeq 6000, 1.3M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_000576695.1 (Scaffold, strain=CBS 1993; the species' reference, another strain).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Lnot**: *Lachancea nothofagi* (Saccharomycetes; group A). Isolate CBS 11611, SAMN55901273. Genome 11.3 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 2.79 Gb (247x, mean read 3.4 kb), chemistry `r10`, median read Q24.4:
  SRR37344459 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344485 (Illumina NovaSeq 6000, 2.7M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_900074755.1 (Chromosome, na; the species' reference, another strain).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Pman**: *Pichia manshurica* (Pichiomycetes; group A). Isolate YM63, SAMD00164030. Genome 11.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 12.15 Gb (1024x, mean read 16.2 kb), chemistry `r9`, median read Q10.3:
  DRR173348 (GridION, 2019; same BioSample) in PRJDB8053: [135]
- WGS:
  DRR173347 (NextSeq 500, 2.3M pairs in all; same BioSample) in PRJDB8053: [135]
- Compare with GCA_005406165.1 (Contig, strain=YM63; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

### w-08

WGS; 5 species of 11.7 to 12.1 Mb; 4.3 GB to download. Hi-C libraries: none.

**Hvin**: *Hanseniaspora vineae* (Saccharomycetes; group A). Isolate AWRI5769_A2, SAMN47542066. Genome 11.7 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 2.26 Gb (194x, mean read 7.4 kb), chemistry `r9`, median read Q10.9:
  SRR32873924 (PromethION, 2025; same BioSample) in PRJNA1231130: [120]
- WGS:
  SRR32873943 (Illumina NovaSeq 6000, 4.7M pairs in all; same BioSample) in PRJNA1231130: [120]
- Compare with GCA_050947685.1 (Complete Genome, strain=AWRI5769_A2; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Iver**: *Insectozyma verbasci* (Pichiomycetes; group A). Isolate no strain given, SAMEA111396568. Genome 12.1 Mb (median of assemblies); genetic code 12.

- Nanopore, 1.92 Gb (159x, mean read 9.7 kb), chemistry `r9`, median read Q11.2:
  ERR10286775 (MinION, 2022; same BioSample) in PRJEB56292: [136]
- WGS:
  ERR10286776 (Illumina NovaSeq 6000, 82.8M pairs in all; same BioSample) in PRJEB56292: [136]
- Compare with GCA_947670415.1 (Contig, na; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Lspa**: *Lizanozyma spartinae* (Pichiomycetes; group A). Isolate 128-CS, SAMN44101730. Genome 12.1 Mb (median of assemblies), 8 chromosomes; genetic code 12.

- Nanopore, 0.34 Gb (28x, mean read 4.9 kb), chemistry `r9`, median read Q11.5:
  SRR30976945 (MinION, 2024; same BioSample) in PRJNA1164417: [137]
- WGS:
  SRR30976946 (Illumina NovaSeq X, 3.8M pairs in all; same BioSample) in PRJNA1164417: [137]
- Compare with GCA_051362435.1 (Complete Genome, na; the species' reference, another strain).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Pocc**: *Pichia occidentalis* (Pichiomycetes; group A). Isolate ApC, SAMN30286403. Genome 11.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.91 Gb (162x, mean read 1.5 kb), chemistry `r9`, median read Q8.6:
  SRR21034916 (MinION, 2023; same BioSample) in PRJNA869107: [138] (published 2018, before the runs' release in 2023), [139] (published 2019, before the runs' release in 2023); also cited by [140], [141]
- WGS:
  SRR21034917 (Illumina iSeq 100, 0.7M pairs in all; same BioSample) in PRJNA869107: [138] (published 2018, before the runs' release in 2023), [139] (published 2019, before the runs' release in 2023); also cited by [140], [141]
- Compare with GCA_030142935.1 (Contig, strain=ApC; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Scap**: *Schwanniomyces capriottii* (Pichiomycetes; group A). Isolate UCD805, SAMN37456362. Genome 12.1 Mb (median of assemblies); genetic code 12.

- Nanopore, 0.39 Gb (32x, mean read 6.4 kb), chemistry `r9`, median read Q12.4:
  SRR26109698 (MinION, 2023; same BioSample) in PRJNA1018912: [142]
- WGS:
  SRR26109203 (Illumina NovaSeq 6000, 7.4M pairs in all; same BioSample) in PRJNA1018912: [142]
- Compare with GCA_032927745.1 (Contig, strain=UCD805; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

### w-09

WGS; 5 species of 12.2 to 12.4 Mb; 5.6 GB to download. Hi-C libraries: none.

**Dhan**: *Debaryomyces hansenii* (Pichiomycetes; group A). Isolate KCTC 27743,missing, SAMN13008417. Genome 12.2 Mb, 7 chromosomes; genetic code 12.

- Nanopore, 4.32 Gb (355x, mean read 15.2 kb), chemistry `r9`, median read Q10.7:
  SRR19837493 (MinION, 2023; same BioSample) in PRJNA576775: [143]
- WGS:
  SRR19837492 (Illumina NovaSeq 6000, 7.1M pairs in all; same BioSample) in PRJNA576775: [143]
- Compare with GCA_028412075.1 (Complete Genome, strain=KCTC 27743; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `debaryomyces_hansenii` (shares *Debaryomyces hansenii*).

**Kqin**: *Komagataea qinlingensis* (Saccharomycetes; group A). Isolate no strain given, SAMEA118333350. Genome 12.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.49 Gb (201x, mean read 5.6 kb), chemistry `r10`, median read Q15.1:
  ERR15004450 (GridION, 2025; same BioSample) in PRJEB89409: [144]
- WGS:
  ERR15004467 (Illumina MiSeq, 10.2M pairs in all; same BioSample) in PRJEB89409: [144]
- Compare with GCA_030563005.1 (Scaffold, strain=CBS 9768; the species' reference, another strain).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Nbra**: *Nakaseomyces bracarensis* (Saccharomycetes; group A). Isolate CBM3, SAMN36816211. Genome 12.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 46.69 Gb (3784x, mean read 12.0 kb), chemistry `NA`, median read Q14.8:
  SRR25783649 (MinION, 2024; same BioSample) in PRJNA1001830: [145]
- WGS:
  SRR25783654 (Illumina HiSeq 2500, 28.8M pairs in all; same BioSample) in PRJNA1001830: [145]
- Compare with GCA_045282275.1 (Contig, strain=CBM3; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).
- Note: chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Pfab**: *Petasospora fabianii* (Saccharomycetes; group A). Isolate JOY008, SAMN14051719. Genome 12.3 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 0.67 Gb (55x, mean read 7.4 kb), chemistry `r9`, median read Q8.5:
  SRR11058199 (MinION, 2021; same BioSample) in PRJNA605184: no paper found (searched by hand too)
- WGS:
  SRR11058201 (Illumina HiSeq 2500, 4.2M pairs in all; same BioSample) in PRJNA605184: no paper found (searched by hand too)
- Compare with GCA_022641835.1 (Complete Genome, ecotype=Missouri; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Tony**: *Taiozyma onychis* (Saccharomycetes; group A). Isolate no strain given, SAMEA122777743. Genome 12.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.03 Gb (728x, mean read 8.5 kb), chemistry `NA`, median read Q14.9:
  ERR17369218 (PromethION, 2026; same BioSample) in PRJEB114437: [146]
- WGS:
  ERR17369219 (NextSeq 500, 9.7M pairs in all; same BioSample) in PRJEB114437: [146]
- Compare with GCA_984806805.1 (Contig, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).
- Note: chemistry: median read Q14.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-10

WGS; 5 species of 12.4 to 12.7 Mb; 5 GB to download. Hi-C libraries: none.

**Hbur**: *Hyphopichia burtonii* (Pichiomycetes; group A). Isolate NCYC 439 (CBS 2352), SAMN55901280. Genome 12.4 Mb (median of assemblies), 8 chromosomes; genetic code 12.

- Nanopore, 9.57 Gb (770x, mean read 7.8 kb), chemistry `r10`, median read Q30.3:
  SRR37344453 (PromethION, 2026; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- WGS:
  SRR37344442 (Illumina NovaSeq 6000, 12.1M pairs in all; same BioSample) in PRJNA1426933: no paper found (searched by hand too)
- Compare with GCA_003856795.1 (Complete Genome, na; the species' reference, another strain).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Kdel**: *Kregervanrija delftensis* (Pichiomycetes; group A). Isolate NCC-J, SAMN18109229. Genome 12.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.33 Gb (107x, mean read 16.0 kb), chemistry `r9`, median read Q11.6:
  SRR13883852 (MinION, 2021; same BioSample) in PRJNA706002: [147]
- WGS:
  SRR13883851 (Illumina iSeq 100, 1.0M pairs in all; same BioSample) in PRJNA706002: [147]
- Compare with GCA_019155655.1 (Contig, strain=NCC-J; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Ngla**: *Nakaseomyces glabratus* (Saccharomycetes; group A). Isolate C1, SAMN33739055. Genome 12.7 Mb, 13 chromosomes; genetic code 1.

- Nanopore, 1.07 Gb (84x, mean read 27.0 kb), chemistry `NA`, median read Q13.7:
  SRR23829391 (MinION, 2023; same BioSample) in PRJNA944162: [148]
- WGS:
  SRR23829462 (NextSeq 550, 2.3M pairs in all; same BioSample) in PRJNA944162: [148]
- Compare with GCA_010111755.1 (Chromosome, strain=ATCC 2001; the species' reference, another strain).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).
- Note: chemistry: median read Q13.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**PhafSpUCD2329**: *Phaffomycetaceae sp. UCD2329* (Saccharomycetes; group A). Isolate UCD2329, SAMEA120419281. Genome 12.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.55 Gb (360x, mean read 3.4 kb), chemistry `r10`, median read Q19.5:
  ERR15761579 (MinION, 2025; same BioSample) in PRJEB97772: no paper found (searched by hand too)
- WGS:
  ERR15761578 (NextSeq 2000, 28.4M pairs in all; same BioSample) in PRJEB97772: no paper found (searched by hand too)
- Compare with GCA_977014405.1 (Contig, strain=UCD2329; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**Slud**: *Saccharomycodes ludwigii* (Saccharomycetes; group A). Isolate Sdl-122, SAMN13064123. Genome 12.5 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 0.42 Gb (34x, mean read 4.3 kb), chemistry `r9`, median read Q5.2:
  SRR12003100 (MinION, 2021; same BioSample) in PRJNA28063: [149]
- WGS:
  SRR10348267 (Illumina MiSeq, 2.0M pairs in all; same BioSample) in PRJNA28063: [149]
- Compare with GCA_020623615.1 (Chromosome, strain=Sdl-122; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

### w-11

WGS; 5 species of 12.7 to 13.2 Mb; 5.3 GB to download. Hi-C libraries: none.

**Bari**: *Blastobotrys aristatus* (Dipodascomycetes; group A). Isolate UCD613, SAMEA110666422. Genome 13.2 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 0.54 Gb (41x, mean read 3.5 kb), chemistry `r9`, median read Q11.8:
  ERR10089554, ERR10089555 (MinION, 2022; same BioSample) in PRJEB55420: [150]
- WGS:
  ERR10089553 (DNBSEQ-G400, 12.2M pairs in all; same BioSample) in PRJEB55420: [150]
- Compare with GCA_946409495.1 (Complete Genome, strain=UCD613; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

**Bbru**: *Brettanomyces bruxellensis* (Pichiomycetes; group A). Isolate no strain given, SAMEA4873204. Genome 13.2 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 7.01 Gb (533x, mean read 6.0 kb), chemistry `r9`, median read Q10.3:
  ERR2764776 (MinION, 2020; same BioSample) in PRJEB28420: [151], [152]
- WGS:
  ERR2764725 (Illumina HiSeq 2500, 10.9M pairs in all; same BioSample) in PRJEB28420: [151], [152]
- Compare with GCA_011074885.2 (Complete Genome, strain=UCD 2041; the species' reference, another strain).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Kflu**: *Kregervanrija fluxuum* (Pichiomycetes; group A). Isolate NCYC 4492, SAMEA123291854. Genome 12.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.12 Gb (167x, mean read 4.2 kb), chemistry `r10`, median read Q15.5:
  ERR17691141 (MinION, 2026; same BioSample) in PRJEB123523: [153]
- WGS:
  ERR17691143 (NextSeq 500, 10.8M pairs in all; same BioSample) in PRJEB123523: [153]
- Compare with GCA_987432755.1 (Contig, strain=NCYC 4492; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Lthe**: *Lodderomyces theae* (Pichiomycetes; group A). Isolate 2019I146, SAMN14667422. Genome 13.0 Mb (median of assemblies); genetic code 12.

- Nanopore, 0.20 Gb (15x, mean read 1.7 kb), chemistry `r9`, median read Q10.7:
  SRR11602130 (MinION, 2020; same BioSample) in PRJNA600777: [154]
- WGS:
  SRR11602131 (Illumina NovaSeq 6000, 4.9M pairs in all; same BioSample) in PRJNA600777: [154]
- Compare with GCA_013368535.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `lodderomyces_elongisporus` (shares *Lodderomyces*).

**Wsol**: *Waltiozyma solani* (Saccharomycetes; group A). Isolate UCD2211, SAMEA120225836. Genome 12.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.96 Gb (75x, mean read 2.3 kb), chemistry `r10`, median read Q18.8:
  ERR15761027 (MinION, 2025; same BioSample) in PRJEB97773: [155]
- WGS:
  ERR15652871 (NextSeq 2000, 35.1M pairs in all; same BioSample) in PRJEB97773: [155]
- Compare with GCA_977014385.1 (Contig, strain=UCD2211; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

### w-12

WGS; 5 species of 13.3 to 13.6 Mb; 6.4 GB to download. Hi-C libraries: none.

**Apin**: *Arxiozyma pintolopesii* (Saccharomycetes; group A). Isolate W26G, SAMN34998510. Genome 13.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.19 Gb (456x, mean read 4.3 kb), chemistry `r10`, median read Q15.2:
  SRR24686498 (GridION, 2024; same BioSample) in PRJNA962598: [156]
- WGS:
  SRR24479214 (Illumina NovaSeq 6000, 19.8M pairs in all; same BioSample) in PRJNA962598: [156]
- Compare with GCA_042140155.1 (Contig, strain=W26G; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Bano**: *Brettanomyces anomalus* (Pichiomycetes; group A). Isolate CBS 8139, SAMN12257690. Genome 13.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.65 Gb (122x, mean read 5.6 kb), chemistry `r9`, median read Q9.9:
  SRR9914333 (MinION, 2019; same BioSample) in PRJNA554210: [31]
- WGS:
  SRR9690083 (Illumina MiSeq, 5.0M pairs in all; same BioSample) in PRJNA554210: [31]
- Compare with GCA_011074815.1 (Contig, strain=CBS 8139; the reads' own BioSample).
- BUSCO `pichiaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Pichiomycetes*).

**Drug**: *Diutina rugosa* (Pichiomycetes; group A). Isolate CBS613, SAMEA115479787. Genome 13.5 Mb (median of assemblies), 5 chromosomes; genetic code 12.

- Nanopore, 1.77 Gb (131x, mean read 8.0 kb), chemistry `r9`, median read Q6.5:
  ERR12862725 (GridION, 2024; same BioSample) in PRJEB74660: no paper found (searched by hand too); related: [157]
- WGS:
  ERR12862726 (Illumina NovaSeq 6000, 13.8M pairs in all; same BioSample) in PRJEB74660: no paper found (searched by hand too); related: [157]
- Compare with GCA_965362145.1 (Complete Genome, strain=CBS613; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Psyl**: *Petasospora sylvatica* (Saccharomycetes; group A). Isolate UCD1060, SAMEA116100919. Genome 13.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.00 Gb (74x, mean read 7.1 kb), chemistry `r9`, median read Q10.1:
  ERR13731842 (MinION, 2024; same BioSample) in PRJEB79408: [158]
- WGS:
  ERR13731774 (NextSeq 2000, 11.4M pairs in all; same BioSample) in PRJEB79408: [158]
- Compare with GCA_964273355.1 (Contig, strain=UCD1060; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

**SaccSpB70791**: *Saccharomycodes sp. B7079-1* (Saccharomycetes; group A). Isolate CBS 12643, SAMN52926805. Genome 13.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.10 Gb (158x, mean read 5.1 kb), chemistry `r10`, median read Q22.4:
  SRR36083338 (PromethION, 2025; same BioSample) in PRJNA961205: [26]
- WGS:
  SRR36267484 (Illumina NovaSeq X Plus, 8.5M pairs in all; same BioSample) in PRJNA961205: [26]
- Compare with GCA_054085705.1 (Contig, strain=CBS 12643; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetes*).

### w-13

WGS; 5 species of 13.7 to 14.7 Mb; 6 GB to download. Hi-C libraries: none.

**Ahet**: *Arxiozyma heterogenica* (Saccharomycetes; group A). Isolate Y27499, SAMN37308995. Genome 14.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.46 Gb (102x, mean read 5.7 kb), chemistry `r10`, median read Q20.7:
  SRR25935783 (MinION, 2024; same BioSample) in PRJNA936566: [159], [160]
- WGS:
  SRR25935784 (Illumina NovaSeq 6000, 8.5M pairs in all; same BioSample) in PRJNA936566: [159], [160]
- Compare with GCA_036320825.1 (Contig, strain=Y27499; the reads' own BioSample).
- BUSCO `saccharomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `eremothecium_gossypii` (shares *Saccharomycetaceae*).

**Cang**: *[Candida] anglica* (Pichiomycetes; group A). Isolate 29B2s-10 = CLIB4031, SAMEA114059687. Genome 13.7 Mb, 8 chromosomes; genetic code 12.

- Nanopore, 1.69 Gb (123x, mean read 9.0 kb), chemistry `r9`, median read Q6.0:
  ERR11709942 (GridION, 2023; same BioSample) in PRJEB64327: [161]
- WGS:
  ERR11709943 (Illumina NovaSeq 6000, 12.3M pairs in all; same BioSample) in PRJEB64327: [161]
- Compare with GCA_963924405.1 (Complete Genome, strain=29B2s-10; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Dcat**: *Diutina catenulata* (Pichiomycetes; group A). Isolate 25B2s-01, SAMEA116321359. Genome 14.7 Mb, 6 chromosomes; genetic code 12.

- Nanopore, 1.01 Gb (69x, mean read 14.1 kb), chemistry `r9`, median read Q8.9:
  ERR13898138, ERR13898140 (PromethION, 2025; same BioSample) in PRJEB81705: [162]
- WGS:
  ERR13898137 (Illumina NovaSeq 6000, 11.9M pairs in all; same BioSample) in PRJEB81705: [162]
- Compare with GCA_965358665.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Fsak**: *Fermentozyma sake* (Pichiomycetes; group A). Isolate UCD2293, SAMEA120419278. Genome 13.7 Mb (median of assemblies); genetic code 12.

- Nanopore, 0.61 Gb (45x, mean read 6.3 kb), chemistry `r9`, median read Q8.9:
  ERR15761577 (MinION, 2025; same BioSample) in PRJEB97774: [163]
- WGS:
  ERR15761576 (NextSeq 2000, 43.7M pairs in all; same BioSample) in PRJEB97774: [163]
- Compare with GCA_977014415.1 (Contig, strain=UCD2293; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Debaryomycetaceae*).

**Tbla**: *Tardiomyces blankii* (Dipodascomycetes; group A). Isolate ABL, SAMN30360706. Genome 14.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.02 Gb (343x, mean read 4.2 kb), chemistry `r9`, median read Q6.9:
  SRR21134409 (MinION, 2022; same BioSample) in PRJNA859419: no paper found (searched by hand too)
- WGS:
  SRR21134410 (Illumina HiSeq 2500, 14.1M pairs in all; same BioSample) in PRJNA859419: no paper found (searched by hand too)
- Compare with GCA_024734315.1 (Contig, strain=ABL; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

### w-14

WGS; 5 species of 15.5 to 17.6 Mb; 7.5 GB to download. Hi-C libraries: none.

**Cdeu**: *Cryptococcus deuterogattii* (Tremellomycetes; group A). Isolate G1, SAMN18738555. Genome 17.6 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 2.25 Gb (128x, mean read 16.5 kb), chemistry `r9`, median read Q6.5:
  SRR14698319 (PromethION, 2026; same BioSample) in PRJNA721775: [164] (published 2022, before the runs' release in 2026)
- WGS:
  SRR14698315 (HiSeq X Ten, 23.9M pairs in all; same BioSample) in PRJNA721775: [164] (published 2022, before the runs' release in 2026)
- Compare with GCA_002954075.1 (Chromosome, na; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).

**Mcla**: *Magnusiomyces clavatus* (Dipodascomycetes; group A). Isolate 7417019402, SAMN46708367. Genome 17.6 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 6.48 Gb (369x, mean read 7.8 kb), chemistry `NA`, median read Q13.4:
  SRR35065752 (MinION, 2025; same BioSample) in PRJNA1220052: [165]
- WGS:
  SRR35065753 (Illumina MiSeq, 9.6M pairs in all; same BioSample) in PRJNA1220052: [165]
- Compare with GCA_051013725.1 (Chromosome, na; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).
- Note: chemistry: median read Q13.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**MetscSpNBRC1150**: *Metschnikowia sp. NBRC 115074* (Pichiomycetes; group A and B). Isolate NBRC 115074, SAMD00634373. Genome 16.3 Mb (genus median); genetic code 12.

- Nanopore, 9.96 Gb (611x, mean read 3.3 kb), chemistry `r9`, median read Q12.4:
  DRR495299 (MinION, 2025; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- WGS:
  DRR495298 (DNBSEQ-G400, 16.9M pairs in all; same BioSample) in PRJDB16285: no paper found (searched by hand too); related: [64]
- No assembly of the species in NCBI to compare with.
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).
- Note: genome size the genus' median: no assembly of the species.

**Rsph**: *Rhodotorula sphaerocarpa* (Microbotryomycetes; group A). Isolate NRRL Y-7192, SAMN31526682. Genome 17.5 Mb, 17 chromosomes; genetic code 1.

- Nanopore, 0.68 Gb (39x, mean read 6.1 kb), chemistry `r9`, median read Q12.9:
  SRR32234009, SRR32234010, SRR32234011 (MinION, 2025; same BioSample) in PRJNA895905: [166] (likely)
- WGS:
  SRR32234012 (Illumina NovaSeq 6000, 37.5M pairs in all; same BioSample) in PRJNA895905: [166] (likely)
- Compare with GCA_060419215.1 (Contig, strain=NRRL Y-7192; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**Sver**: *Schizosaccharomyces versatilis (nom. inval.)* (Schizosaccharomycetes; group A). Isolate CBS 103, SAMN34994543. Genome 15.5 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 94.30 Gb (6091x, mean read 43.8 kb), chemistry `NA`, median read Q13.2:
  SRR25208122 (PromethION, 2023; same BioSample) in PRJNA970102: [48]
- WGS:
  SRR24463226 (Illumina NovaSeq 6000, 8.1M pairs in all; same BioSample) in PRJNA970102: [48]
- Compare with GCA_032882995.1 (Complete Genome, strain=CBS 103; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `schizosaccharomyces_pombe` (shares *Schizosaccharomyces*).
- Note: chemistry: median read Q13.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-15

WGS; 5 species of 17.6 to 19.1 Mb; 7.3 GB to download. Hi-C libraries: none.

**Cdec**: *Cryptococcus decagattii* (Tremellomycetes; group A). Isolate CBS 11687, SAMN39925060. Genome 17.8 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 6.13 Gb (345x, mean read 4.3 kb), chemistry `r10`, median read Q17.4:
  SRR35631413 (MinION, 2025; same BioSample) in PRJNA1075802: [167]
- WGS:
  SRR35631414 (NextSeq 2000, 3.8M pairs in all; same BioSample) in PRJNA1075802: [167]
- Compare with GCA_036417295.1 (Complete Genome, strain=7685027; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).

**KwonSpDSM27419**: *Kwoniella sp. DSM 27419* (Tremellomycetes; group A). Isolate DSM 27419, SAMN15950875. Genome 18.1 Mb, 18 chromosomes; genetic code 1.

- Nanopore, 1.59 Gb (88x, mean read 3.8 kb), chemistry `r9`, median read Q11.9:
  SRR27399873 (MinION, 2024; same BioSample) in PRJNA660484: [16]
- WGS:
  SRR27399872 (Illumina HiSeq 4000, 17.7M pairs in all; same BioSample) in PRJNA660484: [16]
- Compare with GCA_036428645.1 (Chromosome, strain=DSM 27419; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Lmar**: *Lipomyces maratuensis* (Lipomycetes; group A and B). Isolate NBRC 11028, SAMN63247433. Genome 19.1 Mb (genus median); genetic code 1.

- Nanopore, 2.51 Gb (132x, mean read 10.3 kb), chemistry `r10`, median read Q15.4:
  SRR40782941 (PromethION, 2026; same BioSample) in PRJNA1531576: no paper found (searched by hand too)
- WGS:
  SRR40782942 (Illumina NovaSeq X, 14.7M pairs in all; same BioSample) in PRJNA1531576: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Saccharomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**Mant**: *Moesziomyces antarcticus* (Ustilaginomycetes; group A). Isolate Styx25C50m-22, SAMN43984134. Genome 18.3 Mb (median of assemblies), 26 chromosomes; genetic code 1.

- Nanopore, 5.53 Gb (303x, mean read 10.1 kb), chemistry `r10`, median read Q20.5:
  SRR30915987 (PromethION, 2024; same BioSample) in PRJNA1167009: [168]
- WGS:
  SRR30915988 (Illumina NovaSeq 6000, 19.6M pairs in all; same BioSample) in PRJNA1167009: [168]
- Compare with GCA_043791915.1 (Contig, strain=Styx25C50m-22; the reads' own BioSample).
- BUSCO `ustilaginomycetes_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginales*).

**MicrSpJL201**: *Microbotryomycetes sp. JL201* (Microbotryomycetes; group A). Isolate JL201, SAMN31367384. Genome 17.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.44 Gb (25x, mean read 4.2 kb), chemistry `r9`, median read Q3.1:
  SRR35302261 (PromethION, 2025; same BioSample) in PRJNA892096: [169] (likely)
- WGS:
  SRR35302260 (NextSeq 2000, 5.5M pairs in all; same BioSample) in PRJNA892096: [169] (likely)
- Compare with GCA_033819885.2 (Contig, na; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

### w-16

WGS; 5 species of 18.6 to 19.4 Mb; 7.2 GB to download. Hi-C libraries: none.

**Apan**: *Anthracocystis panici-leucophaei* (Ustilaginomycetes; group A). Isolate SPL10, SAMN15629615. Genome 18.8 Mb, 22 chromosomes; genetic code 1.

- Nanopore, 0.42 Gb (22x, mean read 6.0 kb), chemistry `r9`, median read Q9.6:
  SRR12314150 (MinION, 2020; same BioSample) in PRJNA648134: [170]
- WGS:
  SRR12314149 (Illumina MiSeq, 0.7M pairs in all; same BioSample) in PRJNA648134: [170]
- Compare with GCA_014826065.1 (Complete Genome, strain=SPL10; the reads' own BioSample).
- BUSCO `ustilaginomycetes_odb12`; BRAKER3 with AUGUSTUS's `ustilago_maydis` (shares *Ustilaginales*).

**CrypSpNCYC1536**: *Cryptococcus sp. NCYC 1536* (Tremellomycetes; group A and B). Isolate NCYC 1536, SAMN39706855. Genome 18.6 Mb (genus median); genetic code 1.

- Nanopore, 0.79 Gb (43x, mean read 2.7 kb), chemistry `r10`, median read Q16.7:
  SRR35632158 (MinION, 2025; same BioSample) in PRJNA1071649: [167]
- WGS:
  SRR35632159 (Illumina NovaSeq 6000, 9.6M pairs in all; same BioSample) in PRJNA1071649: [167]
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).
- Note: genome size the genus' median: no assembly of the species.

**Pfru**: *Peltaster fructicola* (Dothideomycetes; group A). Isolate LNHT1506, SAMN04012580. Genome 19.0 Mb, 5 chromosomes; genetic code 1.

- Nanopore, 7.72 Gb (406x, mean read 18.5 kb), chemistry `r9`, median read Q10.8:
  SRR11481813 (GridION, 2020; same BioSample) in PRJNA293964: [171] (published 2016, before the runs' release in 2020); also cited by [172]
- WGS:
  SRR2188474 (Illumina HiSeq 2000, 26.8M pairs in all; same BioSample) in PRJNA293964: [171]; also cited by [172]
- Compare with GCA_001592805.2 (Complete Genome, strain=LNHT1506; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Rdai**: *Rhodotorula dairenensis* (Microbotryomycetes; group A). Isolate NRRL Y-2504, SAMN31527005. Genome 19.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.39 Gb (72x, mean read 4.5 kb), chemistry `NA`, median read Q14.4:
  SRR32231560, SRR32231561 (MinION, 2025; same BioSample) in PRJNA895930: [166] (likely)
- WGS:
  SRR32231563 (Illumina NovaSeq 6000, 53.4M pairs in all; same BioSample) in PRJNA895930: [166] (likely)
- Compare with GCA_062050976.1 (Scaffold, strain=EXF-13500; the species' reference, another strain).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: median read Q14.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Vcar**: *Vishniacozyma carnescens* (Tremellomycetes; group B). Isolate no strain given, SAMEA118676877. Genome 19.4 Mb (genus median); genetic code 1.

- Nanopore, 2.20 Gb (113x, mean read 20.3 kb), chemistry `NA`, median read Q13.9:
  ERR15235241 (MinION, 2025; same BioSample) in PRJEB88777: [173]
- WGS:
  ERR2799434 (HiSeq X Ten, 9.6M pairs in all; **another strain**) in PRJEB20453: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellales*).
- Note: wgs from another strain: it polishes with that strain's variants; genome size the genus' median: no assembly of the species; chemistry: median read Q13.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-17

WGS; 5 species of 19.1 to 20.1 Mb; 7.6 GB to download. Hi-C libraries: none.

**Bade**: *Bifiguratus adelaidae* (Endogonomycetes; group A). Isolate NRRL66560, SAMN36390714. Genome 19.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.55 Gb (80x, mean read 2.5 kb), chemistry `NA`, median read Q13.5:
  SRR25225368 (MinION, 2023; same BioSample) in PRJNA993281: [174] (published 2017, before the runs' release in 2023)
- WGS:
  SRR25225370 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJNA993281: [174] (published 2017, before the runs' release in 2023)
- Compare with GCA_002261195.1 (Scaffold, strain=AZ0501; the species' reference, another strain).
- BUSCO `mucoromycota_odb12`; BRAKER3 with AUGUSTUS's `rhizopus_oryzae` (shares *Mucoromycotina*).
- Note: chemistry: median read Q13.5: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Cden**: *Cryptococcus deneoformans* (Tremellomycetes; group A). Isolate JEC20, SAMN14647801. Genome 19.1 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 1.56 Gb (82x, mean read 5.4 kb), chemistry `r10`, median read Q20.5:
  SRR35627297 (MinION, 2025; same BioSample) in PRJNA1076182: [175]; also cited by [167]
- WGS:
  SRR11576540 (Illumina HiSeq 4000, 15.7M pairs in all; same BioSample) in PRJNA626676: [176], [175]
- Compare with GCA_056621545.1 (Complete Genome, strain=JEC20; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus neoformans species complex*).

**MetsSpJCM33374**: *Metschnikowia sp. JCM 33374* (Pichiomycetes; group A). Isolate JCM 33374, SAMD00156119. Genome 20.1 Mb (median of assemblies); genetic code 12.

- Nanopore, 0.58 Gb (29x, mean read 5.5 kb), chemistry `r9`, median read Q9.9:
  DRR175722 (MinION, 2019; same BioSample) in PRJDB7861: [177]
- WGS:
  DRR175721 (Illumina MiSeq, 1.2M pairs in all; same BioSample) in PRJDB7861: [177]
- Compare with GCA_005406065.1 (Contig, strain=JCM 33374; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Serinales*).

**Nliq**: *Naganishia liquefaciens* (Tremellomycetes; group A). Isolate CBS 11277, SAMN41776025. Genome 19.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.10 Gb (262x, mean read 2.1 kb), chemistry `NA`, median read Q13.8:
  SRR29346800 (GridION, 2025; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- WGS:
  SRR30253556 (Illumina NovaSeq 6000, 17.8M pairs in all; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- Compare with GCA_013423385.1 (Scaffold, strain=N6; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: median read Q13.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rara**: *Rhodotorula araucariae* (Microbotryomycetes; group A). Isolate NRRL Y-17376, SAMN31527025. Genome 19.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.96 Gb (49x, mean read 3.2 kb), chemistry `NA`, median read Q14.1:
  SRR32229688, SRR32229689 (MinION, 2025; same BioSample) in PRJNA895933: [178]
- WGS:
  SRR32229690 (Illumina NovaSeq 6000, 24.0M pairs in all; same BioSample) in PRJNA895933: [178]
- Compare with GCA_050403085.1 (Contig, strain=JCM3770; the species' reference, another strain).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-18

WGS; 5 species of 18.9 to 20.5 Mb; 8.6 GB to download. Hi-C libraries: none.

**Cneo**: *Cryptococcus neoformans* (Tremellomycetes; group A). Isolate Ftc239-1,Parental isolate, SAMN40758115. Genome 18.9 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 2.94 Gb (155x, mean read 11.0 kb), chemistry `NA`, median read Q14.6:
  SRR28563666 (MinION, 2024; same BioSample) in PRJNA1096649: [179]
- WGS:
  SRR28563667 (Illumina NovaSeq 6000, 12.3M pairs in all; same BioSample) in PRJNA1096649: [179]
- Compare with GCA_052625715.1 (Complete Genome, strain=Ftc239-1; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus neoformans*).
- Note: chemistry: median read Q14.6: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Knew**: *Kwoniella newhampshirensis* (Tremellomycetes; group A). Isolate CBS 13917, SAMN15949446. Genome 20.5 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 4.65 Gb (227x, mean read 3.4 kb), chemistry `r9`, median read Q11.7:
  SRR27408147 (MinION, 2024; same BioSample) in PRJNA660431: [21]
- WGS:
  SRR27408145 (Illumina HiSeq 4000, 7.9M pairs in all; same BioSample) in PRJNA660431: [21]
- Compare with GCA_039105145.1 (Chromosome, strain=CBS 13917; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**MicrSpJL221**: *Microbotryomycetes sp. JL221* (Microbotryomycetes; group A). Isolate JL221, SAMN31367475. Genome 19.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.97 Gb (101x, mean read 4.9 kb), chemistry `r10`, median read Q17.8:
  SRR35302259 (PromethION, 2025; same BioSample) in PRJNA892096: [169] (likely)
- WGS:
  SRR35302258 (NextSeq 2000, 2.6M pairs in all; same BioSample) in PRJNA892096: [169] (likely)
- Compare with GCA_033819875.2 (Contig, na; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**Naur**: *Naematelia aurantialba* (Tremellomycetes; group A). Isolate KIB-N, SAMN46497315. Genome 20.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.53 Gb (420x, mean read 7.6 kb), chemistry `r9`, median read Q9.4:
  SRR32187784 (PromethION, 2026; same BioSample) in PRJNA1217794: no paper found (searched by hand too)
- WGS:
  SRR32187772 (Illumina HiSeq 4000, 18.0M pairs in all; same BioSample) in PRJNA1217794: no paper found (searched by hand too)
- Compare with GCA_062016388.1 (Contig, strain=KIB-N; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellales*).

**Reve**: *Rhodotorula evergladensis* (Microbotryomycetes; group A and B). Isolate DBVPG 7922, SAMN37527015. Genome 20.1 Mb (genus median); genetic code 1.

- Nanopore, 4.31 Gb (214x, mean read 2.2 kb), chemistry `NA`, median read Q13.9:
  SRR32234014 (MinION, 2025; same BioSample) in PRJNA1020632: [166] (likely)
- WGS:
  SRR32234016 (Illumina NovaSeq 6000, 3.2M pairs in all; same BioSample) in PRJNA1020632: [166] (likely)
- No assembly of the species in NCBI to compare with.
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q13.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-19

WGS; 5 species of 18.6 to 21.2 Mb; 8.9 GB to download. Hi-C libraries: none.

**CrypSpDSM10835**: *Cryptococcus sp. DSM 108352* (Tremellomycetes; group A and B). Isolate DSM 108352, SAMN39706860. Genome 18.6 Mb (genus median); genetic code 1.

- Nanopore, 0.79 Gb (43x, mean read 6.9 kb), chemistry `NA`, median read Q13.3:
  SRR35626523 (MinION, 2025; same BioSample) in PRJNA1071655: [180]
- WGS:
  SRR35626524 (Illumina NovaSeq 6000, 27.0M pairs in all; same BioSample) in PRJNA1071655: [180]
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q13.3: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Mpar**: *Magnusiomyces paraingens* (Dipodascomycetes; group A). Isolate CBS 517.90, SAMEA5939090. Genome 21.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.51 Gb (71x, mean read 13.6 kb), chemistry `r9`, median read Q5.7:
  ERR3509916 (MinION, 2019; same BioSample) in PRJEB33997: [181]
- WGS:
  ERR3510534 (HiSeq X Ten, 86.0M pairs in all; same BioSample) in PRJEB33997: [181]
- Compare with GCA_902498895.1 (Contig, strain=CBS 517.90; the reads' own BioSample).
- BUSCO `saccharomycetes_odb12`; BRAKER3 with AUGUSTUS's `yarrowia_lipolytica` (shares *Dipodascales*).

**Nalb**: *Naganishia albida* (Tremellomycetes; group A). Isolate CBS 8646, SAMN41776024. Genome 20.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.18 Gb (106x, mean read 2.2 kb), chemistry `NA`, median read Q14.7:
  SRR29346801 (GridION, 2025; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- WGS:
  SRR30253557 (Illumina NovaSeq 6000, 13.0M pairs in all; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- Compare with GCA_001599735.1 (Scaffold, strain=JCM 2334; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: median read Q14.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rtor**: *Rhodotorula toruloides* (Microbotryomycetes; group A). Isolate IF0880, SAMN37931208. Genome 20.5 Mb (median of assemblies), 17 chromosomes; genetic code 1.

- Nanopore, 3.19 Gb (156x, mean read 9.1 kb), chemistry `r9`, median read Q11.2:
  SRR26473413 (MinION, 2023; same BioSample) in PRJNA607328: [124] (published 2020, before the runs' release in 2023)
- WGS:
  SRR26473412 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJNA607328: [124] (published 2020, before the runs' release in 2023)
- Compare with GCA_037126745.1 (Contig, strain=IF0880; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**TeunSpx**: *Teunia sp.* (Tremellomycetes; group A and B). Isolate JL376, SAMN39934271. Genome 20.8 Mb (genus median); genetic code 1.

- Nanopore, 5.97 Gb (286x, mean read 2.3 kb), chemistry `r10`, median read Q21.0:
  SRR35649340 (MinION, 2026; same BioSample) in PRJNA1076208: no paper found (searched by hand too)
- WGS:
  SRR35649341 (Illumina NovaSeq 6000, 9.3M pairs in all; same BioSample) in PRJNA1076208: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: genome size the genus' median: no assembly of the species.

### w-20

WGS; 5 species of 18.4 to 21.6 Mb; 9.2 GB to download. Hi-C libraries: none.

**Cgat**: *Cryptococcus gattii* (Tremellomycetes; group A). Isolate G2, SAMN18738556. Genome 18.4 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 2.40 Gb (131x, mean read 16.7 kb), chemistry `r9`, median read Q6.7:
  SRR14695757 (PromethION, 2026; same BioSample) in PRJNA721774: [182] (likely) (published 2021, before the runs' release in 2026)
- WGS:
  SRR14695775 (HiSeq X Ten, 4.8M pairs in all; same BioSample) in PRJNA721774: [182] (likely) (published 2021, before the runs' release in 2026)
- Compare with GCA_000185945.1 (Chromosome, strain=WM276; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).

**CystSpDBVPG794**: *Cystobasidium sp. DBVPG 7947* (Cystobasidiomycetes; group A and B). Isolate DBVPG 7947, SAMN37522930. Genome 21.6 Mb (genus median); genetic code 1.

- Nanopore, 0.81 Gb (38x, mean read 7.2 kb), chemistry `NA`, median read Q14.2:
  SRR32234047, SRR32234048, SRR32234049 (MinION, 2025; same BioSample) in PRJNA1020441: no paper found (searched by hand too)
- WGS:
  SRR32234050 (Illumina NovaSeq 6000, 9.7M pairs in all; same BioSample) in PRJNA1020441: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `basidiomycota_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Kpin**: *Kwoniella pini* (Tremellomycetes; group A). Isolate CBS 10737, SAMN01932741. Genome 20.9 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 12.69 Gb (607x, mean read 6.4 kb), chemistry `r9`, median read Q10.6:
  SRR27407525 (MinION, 2024; same BioSample) in PRJNA191226: [16]
- WGS:
  SRR798181 (Illumina HiSeq 2000, 5.1M pairs in all; same BioSample) in PRJNA191226: [16]
- Compare with GCA_000512605.3 (Complete Genome, strain=CBS 10737; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Nade**: *Naganishia adeliensis* (Tremellomycetes; group A). Isolate CBS 9061, SAMN41776023. Genome 21.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.57 Gb (167x, mean read 2.2 kb), chemistry `NA`, median read Q14.0:
  SRR29346802 (GridION, 2025; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- WGS:
  SRR30253558 (Illumina NovaSeq 6000, 27.2M pairs in all; same BioSample) in PRJNA1122144: no paper found (searched by hand too)
- Compare with GCA_012922715.1 (Scaffold, strain=IF1SW-F1; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rpac**: *Rhodotorula pacifica* (Microbotryomycetes; group A). Isolate no strain given, SAMEA117831169. Genome 20.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.28 Gb (62x, mean read 4.4 kb), chemistry `NA`, median read Q13.4:
  ERR14750237 (GridION, 2025; same BioSample) in PRJEB87240: [183] (published 2020, before the runs' release in 2025)
- WGS:
  ERR14750238 (Illumina HiSeq X, 44.7M pairs in all; same BioSample) in PRJEB87240: [183] (published 2020, before the runs' release in 2025)
- Compare with GCA_965239605.3 (Scaffold, na; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: median read Q13.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-21

WGS; 5 species of 18.6 to 25.2 Mb; 10 GB to download. Hi-C libraries: none.

**CrypSpDSM10454**: *Cryptococcus sp. DSM 104549* (Tremellomycetes; group A). Isolate DSM 104549,OR918, SAMN15950498. Genome 18.6 Mb (genus median); genetic code 1.

- Nanopore, 2.84 Gb (153x, mean read 1.4 kb), chemistry `r9`, median read Q12.4:
  SRR27408032 (MinION, 2024; same BioSample) in PRJNA660470: [16]
- WGS:
  SRR27408030 (Illumina HiSeq 4000, 15.0M pairs in all; same BioSample) in PRJNA660470: [16]
- Compare with GCA_036427605.1 (Complete Genome, strain=DSM 104549; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).
- Note: assembled already, as Cryptococcus jaspeensis (GCA_036427605.1): not a species without a genome; genome size the genus' median: no assembly of the species.

**Csan**: *Candida sanyaensis* (Pichiomycetes; group A). Isolate UCD423, SAMEA8974654. Genome 25.0 Mb (median of assemblies); genetic code 12.

- Nanopore, 3.85 Gb (154x, mean read 6.9 kb), chemistry `r9`, median read Q12.5:
  ERR6310792 (MinION, 2021; same BioSample) in PRJEB46370: [184]
- WGS:
  ERR6313261 (Illumina HiSeq 4000, 13.1M pairs in all; same BioSample) in PRJEB46370: [184]
- Compare with GCA_911254575.1 (Contig, strain=UCD423; the reads' own BioSample).
- BUSCO `debaryomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `candida_albicans` (shares *Candida*).

**Isin**: *Isaria sinclairii* (Sordariomycetes; group A). Isolate ATCC 24400,Not applicable, SAMN10578790. Genome 25.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.30 Gb (52x, mean read 1.2 kb), chemistry `r9`, median read Q6.5:
  SRR39111207, SRR39111209 (MinION, 2026; same BioSample) in PRJNA509326: [185], [186]
- WGS:
  SRR38770894 (Illumina MiSeq, 12.5M pairs in all; same BioSample) in PRJNA509326: [185], [186]
- Compare with GCA_054392385.1 (Contig, strain=ATCC 24400; the reads' own BioSample).
- BUSCO `cordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Kfic**: *Kwoniella fici* (Tremellomycetes; group A). Isolate DSM 109064, SAMN39925759. Genome 21.5 Mb, 5 chromosomes; genetic code 1.

- Nanopore, 3.38 Gb (157x, mean read 2.2 kb), chemistry `r10`, median read Q17.1:
  SRR35633029 (MinION, 2025; same BioSample) in PRJNA1075827: [167]
- WGS:
  SRR35633030 (Illumina NovaSeq 6000, 9.1M pairs in all; same BioSample) in PRJNA1075827: [167]
- Compare with GCA_056632915.1 (Complete Genome, strain=DSM 109064; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Rgra**: *Rhodotorula graminis* (Microbotryomycetes; group A). Isolate NRRL Y-2474, SAMN31526759. Genome 20.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.05 Gb (198x, mean read 3.5 kb), chemistry `NA`, median read Q14.9:
  SRR32234020 (MinION, 2025; same BioSample) in PRJNA895909: [166] (likely)
- WGS:
  SRR32234021 (Illumina NovaSeq 6000, 120.6M pairs in all; same BioSample) in PRJNA895909: [166] (likely)
- Compare with GCA_001329695.1 (Scaffold, strain=WP1; the species' reference, another strain).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: median read Q14.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-22

WGS; 5 species of 18.6 to 22.9 Mb; 7.6 GB to download. Hi-C libraries: none.

**CrypSpDSM11120**: *Cryptococcus sp. DSM 111204* (Tremellomycetes; group A and B). Isolate DSM 111204, SAMN39706866. Genome 18.6 Mb (genus median); genetic code 1.

- Nanopore, 0.70 Gb (38x, mean read 3.5 kb), chemistry `r9`, median read Q12.4:
  SRR35626494 (MinION, 2025; same BioSample) in PRJNA1071656: [180]
- WGS:
  SRR35626495 (Illumina NovaSeq 6000, 6.1M pairs in all; same BioSample) in PRJNA1071656: [180]
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).
- Note: genome size the genus' median: no assembly of the species.

**Kshi**: *Kwoniella shivajii* (Tremellomycetes; group A). Isolate CBS 11374, SAMN16387706. Genome 22.2 Mb, 12 chromosomes; genetic code 1.

- Nanopore, 6.58 Gb (297x, mean read 5.5 kb), chemistry `r9`, median read Q9.1:
  SRR27408752 (MinION, 2024; same BioSample) in PRJNA667903: [16]
- WGS:
  SRR27408749 (Illumina HiSeq 4000, 10.4M pairs in all; same BioSample) in PRJNA667903: [16]
- Compare with GCA_035658355.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Rmuc**: *Rhodotorula mucilaginosa* (Microbotryomycetes; group A). Isolate DH4148, SAMN55059426. Genome 20.3 Mb, 18 chromosomes; genetic code 1.

- Nanopore, 4.21 Gb (207x, mean read 1.0 kb), chemistry `r10`, median read Q17.2:
  SRR37106098 (PromethION, 2026; same BioSample) in PRJNA1418719: [187]
- WGS:
  SRR37106099 (NextSeq 2000, 2.0M pairs in all; same BioSample) in PRJNA1418719: [187]
- Compare with GCA_058775505.1 (Chromosome, strain=DH4148; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**UmbeSpWA50703**: *Umbelopsis sp. WA50703* (Umbelopsidomycetes; group A). Isolate WA50703, SAMN38315606. Genome 22.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.59 Gb (26x, mean read 6.0 kb), chemistry `NA`, median read Q13.2:
  SRR26874107 (MinION, 2024; same BioSample) in PRJNA1042639: [188]
- WGS:
  SRR26874108 (Illumina NovaSeq 6000, 12.0M pairs in all; same BioSample) in PRJNA1042639: [188]
- Compare with GCA_053572175.1 (Contig, strain=WA50703; the reads' own BioSample).
- BUSCO `mucoromycota_odb12`; BRAKER3 with AUGUSTUS's `rhizopus_oryzae` (shares *Mucoromycotina*).
- Note: chemistry: median read Q13.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Valb**: *Vanrija albida* (Tremellomycetes; group A). Isolate LG2, SAMN54210590. Genome 22.5 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 4.74 Gb (211x, mean read 5.0 kb), chemistry `r10`, median read Q18.6:
  SRR36515731 (PromethION, 2025; same BioSample) in PRJNA1390994: no paper found (searched by hand too); related: [189]
- WGS:
  SRR36515729 (NextSeq 2000, 4.8M pairs in all; same BioSample) in PRJNA1390994: no paper found (searched by hand too); related: [189]
- Compare with GCA_056149945.1 (Complete Genome, strain=LG2; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).

### w-23

WGS; 5 species of 17.8 to 24.9 Mb; 9.4 GB to download. Hi-C libraries: none.

**Ctet**: *Cryptococcus tetragattii* (Tremellomycetes; group A). Isolate CBS 11718, SAMN39925059. Genome 17.8 Mb; genetic code 1.

- Nanopore, 1.55 Gb (87x, mean read 4.4 kb), chemistry `r10`, median read Q17.1:
  SRR35631563 (MinION, 2025; same BioSample) in PRJNA1075800: [167]
- WGS:
  SRR35631564 (Illumina NovaSeq 6000, 10.3M pairs in all; same BioSample) in PRJNA1075800: [167]
- Compare with GCA_000835755.2 (Chromosome, strain=IND107; the species' reference, another strain).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcus*).

**KwonSpJL210**: *Kwoniella sp. JL210* (Tremellomycetes; group A and B). Isolate JL210, SAMN40089219. Genome 22.8 Mb (genus median); genetic code 1.

- Nanopore, 8.86 Gb (388x, mean read 2.1 kb), chemistry `r10`, median read Q18.0:
  SRR35649336 (MinION, 2026; same BioSample) in PRJNA1079808: no paper found (searched by hand too)
- WGS:
  SRR35649337 (Illumina NovaSeq 6000, 6.1M pairs in all; same BioSample) in PRJNA1079808: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: genome size the genus' median: no assembly of the species.

**Mker**: *Myriodontium keratinophilum* (Eurotiomycetes; group A). Isolate Human,MKD16, SAMN57182963. Genome 24.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.19 Gb (48x, mean read 2.2 kb), chemistry `NA`, median read Q14.9:
  SRR39564914 (GridION, 2026; same BioSample) in PRJNA1451125: [190]
- WGS:
  SRR39564915 (Illumina NovaSeq 6000, 8.5M pairs in all; same BioSample) in PRJNA1451125: [190]
- Compare with GCA_059571305.1 (Contig, strain=MKD16; the reads' own BioSample).
- BUSCO `onygenales_odb12`; BRAKER3 with AUGUSTUS's `coccidioides_immitis` (shares *Onygenales*).
- Note: chemistry: median read Q14.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rdio**: *Rhodotorula diobovata* (Microbotryomycetes; group A). Isolate NRRL Y-7196, SAMN31527002. Genome 20.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.72 Gb (82x, mean read 4.9 kb), chemistry `NA`, median read Q14.8:
  SRR32234017 (MinION, 2025; same BioSample) in PRJNA895929: [166] (likely)
- WGS:
  SRR32234018 (Illumina NovaSeq 6000, 11.3M pairs in all; same BioSample) in PRJNA895929: [166] (likely)
- Compare with GCA_062050973.1 (Scaffold, strain=EXF-6843; the species' reference, another strain).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Smil**: *Sorochytrium milnesiophthora* (Blastocladiomycetes; group A). Isolate CZEUM2018,S1865.1, SAMN37346629. Genome 24.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.20 Gb (169x, mean read 1.8 kb), chemistry `r9`, median read Q12.0:
  SRR26060970 (GridION, 2024; same BioSample) in PRJNA1015119: [191]
- WGS:
  SRR26060971 (Illumina NovaSeq 6000, 28.6M pairs in all; same BioSample) in PRJNA1015119: [191]
- Compare with GCA_051624525.1 (Contig, strain=CZEUM2018; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).

### w-24

WGS; 5 species of 22.2 to 27.6 Mb; 11.6 GB to download. Hi-C libraries: none.

**Kend**: *Kwoniella endophytica* (Tremellomycetes; group A and B). Isolate DSM 106749, SAMN39925099. Genome 22.8 Mb (genus median); genetic code 1.

- Nanopore, 2.10 Gb (92x, mean read 5.0 kb), chemistry `r10`, median read Q21.7:
  SRR35632890 (MinION, 2025; same BioSample) in PRJNA1075824: [167]
- WGS:
  SRR35632891 (Illumina NovaSeq 6000, 9.5M pairs in all; same BioSample) in PRJNA1075824: [167]
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: genome size the genus' median: no assembly of the species.

**LeotSpStyx10C1**: *Leotiomycetes sp. Styx10C10m-37* (Leotiomycetes; group A). Isolate Styx10C10M-37, SAMN43984000. Genome 26.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.70 Gb (175x, mean read 2.0 kb), chemistry `r10`, median read Q19.2:
  SRR30908050 (PromethION, 2024; same BioSample) in PRJNA1166992: [168]
- WGS:
  SRR30908074 (Illumina NovaSeq 6000, 19.3M pairs in all; same BioSample) in PRJNA1166992: [168]
- Compare with GCA_043791855.1 (Contig, strain=Styx10C10M-37; the reads' own BioSample).
- BUSCO `leotiomycetes_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Leotiomycetes*).

**Msco**: *Microbotryum scorzonerae* (Microbotryomycetes; group A). Isolate MH-a2, SAMN44082780. Genome 27.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.32 Gb (84x, mean read 4.3 kb), chemistry `r9`, median read Q10.3:
  SRR31549291 (MinION, 2025; same BioSample) in PRJNA1169769: [192]; also cited by [193], [194]
- WGS:
  SRR31549292 (Illumina MiSeq, 2.5M pairs in all; same BioSample) in PRJNA1169769: [192]; also cited by [193], [194]
- Compare with GCA_049638945.1 (Contig, strain=MH-a2; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

**Pcha**: *Parametarhizium changbaiense* (Sordariomycetes; group A). Isolate SGSF125, SAMN50548981. Genome 27.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.06 Gb (257x, mean read 20.4 kb), chemistry `NA`, median read Q13.4:
  SRR35196979 (PromethION, 2025; same BioSample) in PRJNA1215554: [195]
- WGS:
  SRR35196980 (Illumina NovaSeq 6000, 18.6M pairs in all; same BioSample) in PRJNA1215554: [195]
- Compare with GCA_056747715.1 (Contig, ecotype=Changbai Mountain; the reads' own BioSample).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).
- Note: chemistry: median read Q13.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rkra**: *Rhodotorula kratochvilovae* (Microbotryomycetes; group A). Isolate OB1, SAMN54210591. Genome 22.2 Mb, 17 chromosomes; genetic code 1.

- Nanopore, 12.31 Gb (555x, mean read 3.9 kb), chemistry `r10`, median read Q18.8:
  SRR36515730 (PromethION, 2025; same BioSample) in PRJNA1390994: no paper found (searched by hand too); related: [189]
- WGS:
  SRR36515728 (NextSeq 2000, 4.7M pairs in all; same BioSample) in PRJNA1390994: no paper found (searched by hand too); related: [189]
- Compare with GCA_056149925.1 (Complete Genome, strain=OB1; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).

### w-25

WGS; 5 species of 20.9 to 28.2 Mb; 8.8 GB to download. Hi-C libraries: none.

**Brou**: *Berkeleyomyces rouxiae* (Sordariomycetes; group A). Isolate PM34, SAMN31619303. Genome 28.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.78 Gb (28x, mean read 1.9 kb), chemistry `NA`, median read Q14.0:
  SRR22200105 (MinION, 2025; same BioSample) in PRJNA898645: [196] (published 2023, before the runs' release in 2025)
- WGS:
  SRR22200106 (Illumina HiSeq 2000, 80.7M pairs in all; same BioSample) in PRJNA898645: [196] (published 2023, before the runs' release in 2025)
- Compare with GCA_026151695.1 (Contig, strain=PM34; the same strain).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Ksha**: *Kwoniella shandongensis* (Tremellomycetes; group A). Isolate CBS 12478, SAMN07457167. Genome 21.3 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 1.89 Gb (89x, mean read 5.6 kb), chemistry `r9`, median read Q9.8:
  SRR27397555, SRR27397556 (MinION, 2024; same BioSample) in PRJNA397435: [16]
- WGS:
  SRR27398695 (Illumina HiSeq 4000, 8.3M pairs in all; same BioSample) in PRJNA397435: [16]
- Compare with GCA_008629635.2 (Complete Genome, strain=CBS 12478; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Rmic**: *Rhizopus microsporus* (Mucoromycetes; group A). Isolate CBS 112.586, SAMN59277216. Genome 28.1 Mb (median of assemblies), 13 chromosomes; genetic code 1.

- Nanopore, 1.40 Gb (50x, mean read 3.5 kb), chemistry `NA`, median read Q14.1:
  SRR38428939 (MinION, 2026; same BioSample) in PRJNA1463150: [197]
- WGS:
  SRR38428942 (NextSeq 2000, 27.9M pairs in all; same BioSample) in PRJNA1463150: [197]
- Compare with GCA_058380205.1 (Contig, strain=CBS 112.586; the reads' own BioSample).
- BUSCO `mucorales_odb12`; BRAKER3 with AUGUSTUS's `rhizopus_oryzae` (shares *Rhizopus*).
- Note: chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Rpal**: *Rhodotorula paludigena* (Microbotryomycetes; group A). Isolate BS15, SAMD00428434. Genome 20.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.05 Gb (98x, mean read 6.3 kb), chemistry `r9`, median read Q30.0:
  DRR331670 (PromethION, 2023; same BioSample) in PRJDB12604: [198]
- WGS:
  DRR331671 (Illumina HiSeq 2000, 11.9M pairs in all; same BioSample) in PRJDB12604: [198]
- Compare with GCA_036244875.1 (Contig, strain=BS15; the reads' own BioSample).
- BUSCO `microbotryomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Tmar**: *Talaromyces marneffei* (Eurotiomycetes; group A). Isolate 11CN-20-091, SAMN10960796. Genome 28.2 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 4.42 Gb (157x, mean read 4.7 kb), chemistry `r9`, median read Q9.3:
  SRR8592561 (GridION, 2019; same BioSample) in PRJNA522919: [199]
- WGS:
  SRR10359551 (Illumina HiSeq 4000, 9.2M pairs in all; same BioSample) in PRJNA522919: [199]
- Compare with GCA_009556855.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `eurotiales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Eurotiales*).

### w-26

WGS; 5 species of 26.1 to 29.5 Mb; 10.6 GB to download. Hi-C libraries: none.

**Afum**: *Aspergillus fumigatus* (Eurotiomycetes; group A). Isolate 47-10, SAMN40018856. Genome 29.4 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 1.94 Gb (66x, mean read 2.1 kb), chemistry `NA`, median read Q13.3:
  SRR28035000 (MinION, 2025; same BioSample) in PRJNA1078800: [200]
- WGS:
  SRR28035001 (NextSeq 2000, 20.7M pairs in all; same BioSample) in PRJNA1078800: [200]
- Compare with GCA_040142855.1 (Chromosome, strain=47-10; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillus fumigatus*).
- Note: chemistry: median read Q13.3: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**KwonSpCBS6097**: *Kwoniella sp. CBS 6097* (Tremellomycetes; group A). Isolate CBS 6097, SAMN15950512. Genome 26.1 Mb, 5 chromosomes; genetic code 1.

- Nanopore, 2.47 Gb (95x, mean read 3.9 kb), chemistry `r9`, median read Q12.1:
  SRR27408318, SRR27408319 (MinION, 2024; same BioSample) in PRJNA660472: [16]
- WGS:
  SRR27408317 (Illumina HiSeq 4000, 16.2M pairs in all; same BioSample) in PRJNA660472: [16]
- Compare with GCA_036287355.1 (Complete Genome, strain=CBS 6097; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Loff**: *Laricifomes officinalis* (Agaricomycetes; group A). Isolate F01, SAMN57657796. Genome 29.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.55 Gb (19x, mean read 4.8 kb), chemistry `r9`, median read Q9.9:
  SRR38352409 (PromethION, 2026; same BioSample) in PRJNA1460884: [201]; also cited by [202]
- WGS:
  SRR38352408 (Illumina NovaSeq 6000, 11.6M pairs in all; same BioSample) in PRJNA1460884: [201]; also cited by [202]
- Compare with GCA_059492235.1 (Contig, na; the reads' own BioSample).
- BUSCO `polyporales_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Polyporales*).

**Mrrob**: *Mrakia robertii* (Tremellomycetes; group A). Isolate PAMC 26600, SAMN49875349. Genome 29.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.69 Gb (58x, mean read 1.2 kb), chemistry `r9`, median read Q9.7:
  SRR34438190 (PromethION, 2025; same BioSample) in PRJNA1288782: [203]
- WGS:
  SRR34438189 (Illumina HiSeq 4000, 4.1M pairs in all; same BioSample) in PRJNA1288782: [203]
- Compare with GCA_062070567.1 (Contig, na; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).

**Pthe**: *Phialemonium thermophilum* (Sordariomycetes; group A). Isolate CBS 734.71, SAMN30014916. Genome 28.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.50 Gb (52x, mean read 3.7 kb), chemistry `r9`, median read Q13.0:
  SRR24201959 (MinION, 2024; same BioSample) in PRJNA863076: [204] (published 2019, before the runs' release in 2024)
- WGS:
  SRR20706630 (Illumina NovaSeq 6000, 60.2M pairs in all; same BioSample) in PRJNA863076: [204] (published 2019, before the runs' release in 2024)
- Compare with GCA_042366435.1 (Contig, strain=ATCC 24622; the species' reference, another strain).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

### w-27

WGS; 5 species of 25.2 to 30.4 Mb; 11.5 GB to download. Hi-C libraries: none.

**Abis**: *Agaricus bisporus* (Agaricomycetes; group A). Isolate A7_16, SAMN39861743. Genome 30.4 Mb, 13 chromosomes; genetic code 1.

- Nanopore, 5.31 Gb (175x, mean read 7.9 kb), chemistry `NA`, median read Q13.9:
  SRR27909313 (PromethION, 2024; same BioSample) in PRJNA1074499: [205] (likely)
- WGS:
  SRR27909308 (Illumina HiSeq X, 22.2M pairs in all; same BioSample) in PRJNA1074499: [205] (likely)
- Compare with GCA_000300575.2 (Chromosome, strain=H97; the species' reference, another strain).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).
- Note: chemistry: median read Q13.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Anid**: *Aspergillus nidulans* (Eurotiomycetes; group A). Isolate 5, SAMN35882378. Genome 29.8 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 2.46 Gb (82x, mean read 20.3 kb), chemistry `r9`, median read Q9.7:
  SRR25010831 (PromethION, 2024; same BioSample) in PRJNA987017: [206]
- WGS:
  SRR25010865 (Illumina NovaSeq 6000, 23.7M pairs in all; same BioSample) in PRJNA987017: [206]
- Compare with GCA_041684325.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_nidulans` (shares *Aspergillus nidulans*).

**KwonSpCBS9459**: *Kwoniella sp. CBS 9459* (Tremellomycetes; group A). Isolate CBS 9459, SAMN15950874. Genome 25.2 Mb, 6 chromosomes; genetic code 1.

- Nanopore, 0.92 Gb (36x, mean read 4.9 kb), chemistry `r9`, median read Q11.9:
  SRR27399799 (MinION, 2024; same BioSample) in PRJNA660483: [16]
- WGS:
  SRR27399798 (Illumina HiSeq 4000, 15.6M pairs in all; same BioSample) in PRJNA660483: [16]
- Compare with GCA_036428585.1 (Complete Genome, strain=CBS 9459; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Ocam**: *Ophiocordyceps camponoti-floridani* (Sordariomycetes; group A). Isolate EC05, SAMN13721827. Genome 30.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.23 Gb (273x, mean read 9.8 kb), chemistry `r9`, median read Q5.9:
  SRR10957577 (PromethION, 2021; same BioSample) in PRJNA596481: [207]; also cited by [208]
- WGS:
  SRR10957576 (Illumina MiSeq, 18.4M pairs in all; same BioSample) in PRJNA596481: [207]; also cited by [208]
- Compare with GCA_012980515.1 (Contig, strain=EC05; the reads' own BioSample).
- BUSCO `ophiocordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Pbra**: *Paracoccidioides brasiliensis* (Eurotiomycetes; group A). Isolate Pb60855, SAMN05171537. Genome 29.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.04 Gb (35x, mean read 2.5 kb), chemistry `r9`, median read Q12.7:
  SRR35798944, SRR35798945 (MinION, 2025; same BioSample) in PRJNA1345720: [209] (likely)
- WGS:
  SRR4024748 (Illumina HiSeq 2000, 43.4M pairs in all; same BioSample) in PRJNA322632: [210], [211]; also cited by [212], [213], [214]
- Compare with GCA_062012680.1 (Contig, strain=Pb60855; the reads' own BioSample).
- BUSCO `ajellomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `histoplasma_capsulatum` (shares *Ajellomycetaceae*).
- Note: its nanopore runs differ in quality (Q12.7, Q17.2): R9 and R10 reads may be mixed; the chemistry is the largest run's.

### w-28

WGS; 5 species of 24.9 to 31.5 Mb; 13.5 GB to download. Hi-C libraries: none.

**Aspi**: *Aspergillus spinulosporus* (Eurotiomycetes; group A). Isolate NRRL2395, SAMN35882350. Genome 31.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.69 Gb (118x, mean read 20.2 kb), chemistry `r9`, median read Q10.6:
  SRR25010816 (PromethION, 2024; same BioSample) in PRJNA987017: [206]
- WGS:
  SRR25010860 (Illumina NovaSeq 6000, 24.0M pairs in all; same BioSample) in PRJNA987017: [206]
- Compare with GCA_041684795.1 (Contig, na; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_nidulans` (shares *Aspergillus subgen. Nidulantes*).

**Ayam**: *Albophoma yamanashiensis* (Sordariomycetes; group A). Isolate EHU_M98, SAMN36274349. Genome 31.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 22.54 Gb (717x, mean read 4.0 kb), chemistry `r9`, median read Q6.4:
  SRR25119793 (GridION, 2025; same BioSample) in PRJNA990765: [215]
- WGS:
  SRR25119794 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJNA990765: [215]
- Compare with GCA_051623215.1 (Contig, strain=EHU_M98; the reads' own BioSample).
- BUSCO `ophiocordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Kova**: *Kwoniella ovata* (Tremellomycetes; group A). Isolate CBS 15475, SAMN39925097. Genome 24.9 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 3.16 Gb (127x, mean read 4.5 kb), chemistry `r10`, median read Q21.6:
  SRR35632888 (MinION, 2025; same BioSample) in PRJNA1075822: [167]
- WGS:
  SRR35632889 (Illumina NovaSeq 6000, 3.3M pairs in all; same BioSample) in PRJNA1075822: [167]
- Compare with GCA_056632875.1 (Complete Genome, strain=CBS 15475; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Nbar**: *Nannizziopsis barbatae* (Eurotiomycetes; group A). Isolate USC001, SAMN16091849. Genome 31.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.11 Gb (99x, mean read 28.3 kb), chemistry `r9`, median read Q13.4:
  SRR12659029 (MinION, 2020; same BioSample) in PRJNA662660: [216]
- WGS:
  SRR12659030 (Illumina HiSeq 4000, 199.5M pairs in all; same BioSample) in PRJNA662660: [216]
- Compare with GCA_014964245.1 (Contig, strain=USC001; the reads' own BioSample).
- BUSCO `onygenales_odb12`; BRAKER3 with AUGUSTUS's `coccidioides_immitis` (shares *Onygenales*).

**Pste**: *Polyrhizophydium stewartii* (Chytridiomycetes; group A). Isolate JEL0888, SAMN14816300. Genome 31.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.66 Gb (53x, mean read 3.1 kb), chemistry `NA`, median read Q14.0:
  SRR39793143 (MinION, 2026; same BioSample) in PRJNA629982: [217]
- WGS:
  SRR12904126 (NextSeq 500, 9.5M pairs in all; same BioSample) in PRJNA629982: [217]
- Compare with GCA_027604665.2 (Contig, strain=JEL0888; the reads' own BioSample).
- BUSCO `chytridiomycota_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-29

WGS; 5 species of 24.6 to 31.9 Mb; 14.3 GB to download. Hi-C libraries: none.

**Cgly**: *Coniothyrium glycines* (Dothideomycetes; group A). Isolate Pg-43, SAMN29096751. Genome 31.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 17.52 Gb (551x, mean read 5.0 kb), chemistry `NA`, median read Q13.8:
  SRR20000795 (MinION, 2022; same BioSample) in PRJNA849601: [218]
- WGS:
  SRR20000790 (NextSeq 550, 90.3M pairs in all; same BioSample) in PRJNA849601: [218]
- Compare with GCA_025742365.1 (Contig, strain=Pg-43; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: chemistry: median read Q13.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**DidySpIMI35509**: *Didymella sp. IMI 355093* (Dothideomycetes; group A). Isolate IMI 355093, SAMN30184417. Genome 31.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.76 Gb (151x, mean read 1.0 kb), chemistry `r9`, median read Q9.9:
  SRR20982449 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964705 (Illumina NovaSeq 6000, 34.8M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027946495.1 (Contig, strain=IMI 355093; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Kbes**: *Kwoniella bestiolae* (Tremellomycetes; group A). Isolate CBS 10118, SAMN01932836. Genome 24.6 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 2.12 Gb (86x, mean read 2.5 kb), chemistry `r9`, median read Q12.1:
  SRR26729461, SRR26729462 (MinION, 2023; same BioSample) in PRJNA191321: [16]
- WGS:
  SRR798676 (Illumina HiSeq 2000, 5.1M pairs in all; same BioSample) in PRJNA191321: [16]
- Compare with GCA_000512585.3 (Complete Genome, strain=CBS 10118; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: hic: 1.85e+05 pairs, too few.

**Ptet**: *Podospora tetraspora* (Sordariomycetes; group A). Isolate CBS815.71-sp3,CBS815.71p, SAMN30962396. Genome 31.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.10 Gb (130x, mean read 2.5 kb), chemistry `r9`, median read Q10.6:
  SRR21811636 (MinION, 2023; same BioSample) in PRJNA882797: [220]; also cited by [221], [222], [223]
- WGS:
  SRR21721633 (Illumina NovaSeq 6000, 8.7M pairs in all; same BioSample) in PRJNA882797: [220]; also cited by [221], [222], [223]
- Compare with GCA_027943155.1 (Contig, strain=CBS815.71-sp3; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**SchiSpGE2024c**: *Schizothecium sp. GE-2024c* (Sordariomycetes; group A). Isolate PSN589_F1-sp3, SAMN45420688. Genome 31.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.58 Gb (238x, mean read 11.9 kb), chemistry `r9`, median read Q12.4:
  SRR34720093 (MinION, 2026; same BioSample) in PRJNA1190690: [222], [223]
- WGS:
  SRR32228512 (Illumina NovaSeq 6000, 4.1M pairs in all; same BioSample) in PRJNA1190690: [222], [223]
- Compare with GCA_050708535.2 (Contig, strain=PSN589_F1-sp3; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-30

WGS; 5 species of 23.9 to 32.6 Mb; 12.8 GB to download. Hi-C libraries: none.

**Kdej**: *Kwoniella dejecticola* (Tremellomycetes; group A). Isolate CBS 10117, SAMN01932837. Genome 23.9 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 6.50 Gb (272x, mean read 5.3 kb), chemistry `r9`, median read Q9.6:
  SRR27410147 (MinION, 2024; same BioSample) in PRJNA191322: [16]
- WGS:
  SRR823280 (Illumina HiSeq 2000, 5.2M pairs in all; same BioSample) in PRJNA191322: [16]
- Compare with GCA_000512565.3 (Complete Genome, strain=CBS 10117; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**Ppau**: *Podospora pauciseta* (Sordariomycetes; group A and B). Isolate CBS237.71-, SAMN10977288. Genome 32.2 Mb (genus median); genetic code 1.

- Nanopore, 0.99 Gb (31x, mean read 6.1 kb), chemistry `r9`, median read Q8.9:
  SRR8660947 (MinION, 2019; same BioSample) in PRJNA523441: [224], [225]; also cited by [226]
- WGS:
  SRR8660989 (HiSeq X Ten, 14.2M pairs in all; same BioSample) in PRJNA523441: [224], [225]; also cited by [226]
- No assembly of the species in NCBI to compare with.
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).
- Note: genome size the genus' median: no assembly of the species.

**Prub**: *Penicillium rubens* (Eurotiomycetes; group A). Isolate YAP1, SAMN30182681. Genome 32.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.92 Gb (154x, mean read 1.8 kb), chemistry `NA`, median read Q14.6:
  SRR20972899 (MinION, 2023; same BioSample) in PRJNA867012: [227] (likely)
- WGS:
  SRR20972898 (NextSeq 2000, 7.5M pairs in all; same BioSample) in PRJNA867012: [227] (likely)
- Compare with GCA_028751425.1 (Scaffold, strain=YAP1; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q14.6: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**PseuSpGd267**: *Pseudogymnoascus sp. Gd267* (Leotiomycetes; group A and B). Isolate Gd267, SAMN38447670. Genome 32.0 Mb (genus median); genetic code 1.

- Nanopore, 3.30 Gb (103x, mean read 2.9 kb), chemistry `NA`, median read Q14.1:
  SRR30476785 (GridION, 2025; same BioSample) in PRJNA862744: [228]
- WGS:
  SRR30476796 (Illumina NovaSeq 6000, 29.6M pairs in all; same BioSample) in PRJNA862744: [228]
- No assembly of the species in NCBI to compare with.
- BUSCO `leotiomycetes_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Leotiomycetes*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**SchiSpGE2024f**: *Schizothecium sp. GE-2024f* (Sordariomycetes; group A). Isolate PSN377-sp4, SAMN45420678. Genome 32.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.97 Gb (152x, mean read 5.9 kb), chemistry `r9`, median read Q9.6:
  SRR34720094 (MinION, 2026; same BioSample) in PRJNA1190690: [222], [223]
- WGS:
  SRR32228523 (Illumina NovaSeq 6000, 4.2M pairs in all; same BioSample) in PRJNA1190690: [222], [223]
- Compare with GCA_050708895.2 (Contig, strain=PSN377-sp4; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-31

WGS; 5 species of 23 to 32.8 Mb; 14.5 GB to download. Hi-C libraries: none.

**Asol**: *Alternaria solani* (Dothideomycetes; group A). Isolate 1C, SAMN56294045. Genome 32.8 Mb, 10 chromosomes; genetic code 1.

- Nanopore, 3.79 Gb (115x, mean read 6.2 kb), chemistry `r10`, median read Q19.2:
  SRR37517893 (PromethION, 2026; same BioSample) in PRJNA1430875: [229]
- WGS:
  SRR37517898 (Element AVITI, 14.3M pairs in all; same BioSample) in PRJNA1430875: [229]
- Compare with GCA_002952155.1 (Complete Genome, na; the species' reference, another strain).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Bbas**: *Beauveria bassiana* (Sordariomycetes; group A). Isolate NCHU-143, SAMN47445597. Genome 32.6 Mb (median of assemblies), 12 chromosomes; genetic code 1.

- Nanopore, 2.99 Gb (92x, mean read 6.4 kb), chemistry `r9`, median read Q12.9:
  SRR32764873 (MinION, 2025; same BioSample) in PRJNA1237937: [230]
- WGS:
  SRR32764875 (Illumina HiSeq X, 42.6M pairs in all; same BioSample) in PRJNA1237937: [230]
- Compare with GCA_052674815.1 (Contig, strain=NCHU-143; the reads' own BioSample).
- BUSCO `cordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Dcon**: *Drechmeria coniospora* (Sordariomycetes; group A). Isolate 96282, SAMEA6435472. Genome 32.8 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 5.64 Gb (172x, mean read 13.5 kb), chemistry `r9`, median read Q12.2:
  ERR3997391 (GridION, 2020; same BioSample) in PRJEB35969: [231]
- WGS:
  ERR3997389 (NextSeq 500, 50.6M pairs in all; same BioSample) in PRJEB35969: [231]
- Compare with GCA_001625195.1 (Chromosome, strain=ARSEF 6962; the species' reference, another strain).
- BUSCO `ophiocordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**KwonSpB9012**: *Kwoniella sp. B9012* (Tremellomycetes; group A). Isolate B9013, SAMN02412474. Genome 23.0 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 2.24 Gb (97x, mean read 3.8 kb), chemistry `r9`, median read Q9.6:
  SRR7726484 (MinION, 2020; same BioSample) in PRJNA227933: [16]
- WGS:
  SRR1063292 (Illumina HiSeq 2000, 115.0M pairs in all; same BioSample) in PRJNA227933: [16]
- Compare with GCA_036810365.1 (Complete Genome, strain=B9013; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: its BioSample names strain B9013; its paper (Coelho et al. 2024) and runs, B9012.

**Pexp**: *Penicillium expansum* (Eurotiomycetes; group A). Isolate S1-20, SAMN38507704. Genome 32.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.57 Gb (79x, mean read 1.7 kb), chemistry `NA`, median read Q13.2:
  SRR28409734 (MinION, 2025; same BioSample) in PRJNA1046705: no paper found (searched by hand too)
- WGS:
  SRR28409733 (Illumina iSeq 100, 1.9M pairs in all; same BioSample) in PRJNA1046705: no paper found (searched by hand too)
- Compare with GCA_052818325.1 (Contig, na; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q13.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-32

WGS; 5 species of 23 to 33 Mb; 14.7 GB to download. Hi-C libraries: none.

**Aqua**: *Aspergillus quadrilineatus* (Eurotiomycetes; group A). Isolate 8, SAMN35882376. Genome 32.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.69 Gb (112x, mean read 18.3 kb), chemistry `r9`, median read Q9.8:
  SRR25010818 (PromethION, 2024; same BioSample) in PRJNA987017: [206]
- WGS:
  SRR25010862 (Illumina NovaSeq 6000, 17.6M pairs in all; same BioSample) in PRJNA987017: [206]
- Compare with GCA_041684375.1 (Contig, na; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_nidulans` (shares *Aspergillus subgen. Nidulantes*).

**Ccat**: *Cordyceps cateniannulata* (Sordariomycetes; group A). Isolate Cc-NCHU-213, SAMN60450388. Genome 32.7 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 4.59 Gb (140x, mean read 6.1 kb), chemistry `NA`, median read Q14.7:
  SRR38873976 (MinION, 2026; same BioSample) in PRJNA1471370: no paper found (searched by hand too); related: [232]
- WGS:
  SRR38873977 (Illumina MiSeq, 12.5M pairs in all; same BioSample) in PRJNA1471370: no paper found (searched by hand too); related: [232]
- Compare with GCA_056505955.1 (Complete Genome, strain=GXU-8616; the species' reference, another strain).
- BUSCO `cordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).
- Note: chemistry: median read Q14.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Kbot**: *Kwoniella botswanensis* (Tremellomycetes; group A). Isolate CBS 12716, SAMN02086248. Genome 23.0 Mb, 3 chromosomes; genetic code 1.

- Nanopore, 3.41 Gb (148x, mean read 2.7 kb), chemistry `r9`, median read Q12.5:
  SRR26765850 (MinION, 2023; same BioSample) in PRJNA200568: [16]
- WGS:
  SRR949935 (Illumina HiSeq 2000, 27.5M pairs in all; same BioSample) in PRJNA200568: [16]
- Compare with GCA_036426115.1 (Complete Genome, strain=CBS 12716; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).

**PeniSpF50**: *Penicillium sp. F50* (Eurotiomycetes; group A). Isolate F50, SAMN39472512. Genome 33.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.24 Gb (38x, mean read 1.1 kb), chemistry `NA`, median read Q14.8:
  SRR27708455 (MinION, 2024; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- WGS:
  SRR27708447 (NextSeq 2000, 9.2M pairs in all; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- Compare with GCA_037356195.1 (Scaffold, strain=F50; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**VictSpMUT5898**: *Victoriomyces sp. MUT 5898* (Sordariomycetes; group A and B). Isolate MUT 5898, SAMN16805204. Genome size unknown; genetic code 1.

- Nanopore, 3.85 Gb (depth unknown, mean read 6.0 kb), chemistry `r9`, median read Q12.7:
  SRR24202232 (MinION, 2026; same BioSample) in PRJNA678535: [204] (published 2019, before the runs' release in 2026)
- WGS:
  SRR13083947 (Illumina HiSeq 3000, 67.2M pairs in all; same BioSample) in PRJNA678535: [204] (published 2019, before the runs' release in 2026)
- No assembly of the species in NCBI to compare with.
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).
- Note: genome size unknown: the nanopore depth is not known; genome size unknown.

### w-33

WGS; 5 species of 22.8 to 33.8 Mb; 13.4 GB to download. Hi-C libraries: none.

**Araur**: *Arcopilus aureus* (Sordariomycetes; group A). Isolate XBAa1, SAMN33299303. Genome 33.8 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 7.07 Gb (209x, mean read 5.1 kb), chemistry `r9`, median read Q10.1:
  SRR23489943 (PromethION, 2023; same BioSample) in PRJNA935152: no paper found (searched by hand too); related: [235]
- WGS:
  SRR23489944 (Illumina NovaSeq 6000, 3.1M pairs in all; same BioSample) in PRJNA935152: no paper found (searched by hand too); related: [235]
- Compare with GCA_054372435.1 (Chromosome, strain=MB-11; the species' reference, another strain).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Chaetomiaceae*).

**KwonSpJL263**: *Kwoniella sp. JL263* (Tremellomycetes; group A and B). Isolate JL263, SAMN40034110. Genome 22.8 Mb (genus median); genetic code 1.

- Nanopore, 2.97 Gb (130x, mean read 7.9 kb), chemistry `r10`, median read Q21.1:
  SRR35649338 (MinION, 2026; same BioSample) in PRJNA1079244: no paper found (searched by hand too)
- WGS:
  SRR35649339 (Illumina NovaSeq 6000, 8.5M pairs in all; same BioSample) in PRJNA1079244: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: genome size the genus' median: no assembly of the species.

**PeniSpF51**: *Penicillium sp. F51* (Eurotiomycetes; group A). Isolate F51, SAMN39472513. Genome 33.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.45 Gb (44x, mean read 1.0 kb), chemistry `NA`, median read Q14.8:
  SRR27708454 (MinION, 2024; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- WGS:
  SRR27708446 (NextSeq 2000, 8.3M pairs in all; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- Compare with GCA_037356495.1 (Contig, strain=F51; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**SchiSpGE2024d**: *Schizothecium sp. GE-2024d* (Sordariomycetes; group A). Isolate PSN1042_F1-sp1, SAMN45420738. Genome 33.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.26 Gb (309x, mean read 2.2 kb), chemistry `r9`, median read Q10.2:
  SRR34720091 (MinION, 2026; same BioSample) in PRJNA1190690: [222], [223]
- WGS:
  SRR32228457 (Illumina NovaSeq 6000, 4.9M pairs in all; same BioSample) in PRJNA1190690: [222], [223]
- Compare with GCA_050706655.2 (Contig, strain=PSN1042_F1-sp1; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**VictSpMUT5937**: *Victoriomyces sp. MUT 5937* (Sordariomycetes; group A and B). Isolate MUT 5937, SAMN16815198. Genome size unknown; genetic code 1.

- Nanopore, 3.05 Gb (depth unknown, mean read 6.1 kb), chemistry `r9`, median read Q12.8:
  SRR24202367 (MinION, 2026; same BioSample) in PRJNA678838: [204] (published 2019, before the runs' release in 2026)
- WGS:
  SRR13149180 (Illumina HiSeq 3000, 77.8M pairs in all; same BioSample) in PRJNA678838: [204] (published 2019, before the runs' release in 2026)
- No assembly of the species in NCBI to compare with.
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).
- Note: genome size unknown: the nanopore depth is not known; genome size unknown.

### w-34

WGS; 5 species of 22.8 to 34.2 Mb; 14.1 GB to download. Hi-C libraries: none.

**Aalt**: *Alternaria alternata* (Dothideomycetes; group A). Isolate DZ, SAMN34213655. Genome 33.8 Mb (median of assemblies), 10 chromosomes; genetic code 1.

- Nanopore, 10.59 Gb (313x, mean read 21.8 kb), chemistry `r9`, median read Q9.9:
  SRR24187893 (PromethION, 2023; same BioSample) in PRJNA956484: [236]
- WGS:
  SRR24187892 (Illumina HiSeq 4000, 26.0M pairs in all; same BioSample) in PRJNA956484: [236]
- Compare with GCA_029891365.1 (Complete Genome, strain=DZ; the reads' own BioSample).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**FungSpIPVF433**: *fungal sp. IPV F-433* (; group A). Isolate IPV F-433, SAMN10578791. Genome 34.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.61 Gb (77x, mean read 1.2 kb), chemistry `r9`, median read Q6.6:
  SRR39111208 (MinION, 2026; same BioSample) in PRJNA509326: [185], [186]
- WGS:
  SRR38770893 (Illumina MiSeq, 11.6M pairs in all; same BioSample) in PRJNA509326: [185], [186]
- Compare with GCA_054392365.1 (Contig, strain=IPV F-433; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Fungi*).

**KwonSpDSM10320**: *Kwoniella sp. DSM 103209* (Tremellomycetes; group A and B). Isolate DSM 103209,KT281, SAMN40191360. Genome 22.8 Mb (genus median); genetic code 1.

- Nanopore, 2.24 Gb (98x, mean read 4.1 kb), chemistry `r10`, median read Q17.1:
  SRR35649342 (MinION, 2026; same BioSample) in PRJNA1081897: no paper found (searched by hand too)
- WGS:
  SRR35649343 (Illumina NovaSeq 6000, 7.3M pairs in all; same BioSample) in PRJNA1081897: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Cryptococcaceae*).
- Note: genome size the genus' median: no assembly of the species.

**Mgel**: *Mrakia gelida* (Tremellomycetes; group A). Isolate PAMC 26583, SAMN49875348. Genome 34.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.58 Gb (105x, mean read 5.3 kb), chemistry `r9`, median read Q9.6:
  SRR34438194 (PromethION, 2025; same BioSample) in PRJNA1288782: [203]
- WGS:
  SRR34438193 (Illumina HiSeq 4000, 3.6M pairs in all; same BioSample) in PRJNA1288782: [203]
- Compare with GCA_062070566.1 (Contig, na; the reads' own BioSample).
- BUSCO `tremellomycetes_odb12`; BRAKER3 with AUGUSTUS's `cryptococcus_neoformans_neoformans_B` (shares *Tremellomycetes*).

**PeniSpF22024**: *Penicillium sp. F2(2024)* (Eurotiomycetes; group A). Isolate F2(2024), SAMN39472514. Genome 32.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.45 Gb (44x, mean read 2.7 kb), chemistry `NA`, median read Q13.1:
  SRR27708451 (MinION, 2024; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- WGS:
  SRR27708445 (NextSeq 2000, 6.2M pairs in all; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- Compare with GCA_037414295.1 (Contig, strain=F2(2024); the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q13.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-35

WGS; 5 species of 33.9 to 34.8 Mb; 13 GB to download. Hi-C libraries: none.

**Agai**: *Alternaria gaisen* (Dothideomycetes; group A). Isolate FERA 650, SAMN06205220. Genome 33.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.55 Gb (46x, mean read 8.1 kb), chemistry `r9`, median read Q10.1:
  SRR6997554 (MinION, 2019; same BioSample) in PRJNA360212: [237]
- WGS:
  SRR6997559 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJNA360212: [237]
- Compare with GCA_004156025.2 (Contig, strain=FERA 650; the reads' own BioSample).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pbel**: *Podospora bellae-mahoneyi* (Sordariomycetes; group A). Isolate CBS 112042, SAMN17076440. Genome 34.3 Mb; genetic code 1.

- Nanopore, 2.06 Gb (60x, mean read 3.2 kb), chemistry `r9`, median read Q9.1:
  SRR13295148 (MinION, 2022; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- WGS:
  SRR13251623 (HiSeq X Ten, 16.8M pairs in all; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- Compare with GCA_035222275.1 (Chromosome, strain=CBS 112042; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**Pscl**: *Penicillium sclerotiorum* (Eurotiomycetes; group A). Isolate no strain given, SAMEA8990553. Genome 34.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.33 Gb (39x, mean read 4.0 kb), chemistry `r9`, median read Q11.9:
  ERR6348193 (MinION, 2021; same BioSample) in PRJEB46500: [240] (published 2015, before the runs' release in 2021), [241] (published 2018, before the runs' release in 2021); also cited by [242], [243]
- WGS:
  ERR6348188 (Illumina NovaSeq 6000, 35.6M pairs in all; same BioSample) in PRJEB46500: [240] (published 2015, before the runs' release in 2021), [241] (published 2018, before the runs' release in 2021); also cited by [242], [243]
- Compare with GCA_911649655.1 (Contig, na; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).

**TalaSpF31**: *Talaromyces sp. F31* (Eurotiomycetes; group A). Isolate F31, SAMN39472517. Genome 34.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.32 Gb (38x, mean read 1.5 kb), chemistry `NA`, median read Q14.9:
  SRR27708448 (MinION, 2024; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- WGS:
  SRR27708452 (NextSeq 2000, 8.1M pairs in all; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- Compare with GCA_037356135.1 (Scaffold, strain=F31; the reads' own BioSample).
- BUSCO `eurotiales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Eurotiales*).
- Note: chemistry: median read Q14.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Tree**: *Trichoderma reesei* (Sordariomycetes; group A). Isolate Br_TrR03, SAMN37976417. Genome 34.3 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 2.05 Gb (60x, mean read 4.0 kb), chemistry `r9`, median read Q10.4:
  SRR26595304 (MinION, 2025; same BioSample) in PRJNA1031947: [244] (published 2020, before the runs' release in 2025); also cited by [245]
- WGS:
  SRR26595305 (Illumina MiSeq, 10.1M pairs in all; same BioSample) in PRJNA1031947: [244] (published 2020, before the runs' release in 2025); also cited by [245]
- Compare with GCA_038428105.1 (Contig, strain=Br_TrR03; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### w-36

WGS; 5 species of 34.3 to 35.1 Mb; 14.9 GB to download. Hi-C libraries: none.

**Aten**: *Alternaria tenuissima* (Dothideomycetes; group A). Isolate FERA 1166, SAMN06205223. Genome 34.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.39 Gb (41x, mean read 8.7 kb), chemistry `r9`, median read Q10.0:
  SRR6997555 (MinION, 2019; same BioSample) in PRJNA360212: [237]
- WGS:
  SRR6997562 (Illumina Genome Analyzer II, 14.4M pairs in all; same BioSample) in PRJNA360212: [237]
- Compare with GCA_004156035.1 (Contig, strain=FERA 1166; the reads' own BioSample).
- BUSCO `pleosporaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Ncav**: *Neocucurbitaria cava* (Dothideomycetes; group A). Isolate IMI 356814, SAMN30184418. Genome 34.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.41 Gb (184x, mean read 3.8 kb), chemistry `r9`, median read Q9.5:
  SRR20982448 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964704 (Illumina NovaSeq 6000, 20.2M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027946455.1 (Contig, strain=IMI 356814; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pcom**: *Podospora comata* (Sordariomycetes; group A). Isolate Wa139-, SAMN15214448. Genome 34.5 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 1.87 Gb (54x, mean read 7.9 kb), chemistry `r9`, median read Q9.6:
  SRR12004664 (MinION, 2021; same BioSample) in PRJNA523441: [224] (published 2019, before the runs' release in 2021), [225]; also cited by [226]
- WGS:
  SRR12004665 (HiSeq X Ten, 19.2M pairs in all; same BioSample) in PRJNA523441: [224] (published 2019, before the runs' release in 2021), [225]; also cited by [226]
- Compare with GCA_017354895.1 (Chromosome, strain=Wa139-; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**PeniSpD9**: *Penicillium sp. D9* (Eurotiomycetes; group A). Isolate D9, SAMN39472516. Genome 35.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.14 Gb (61x, mean read 1.1 kb), chemistry `NA`, median read Q14.4:
  SRR27708449 (MinION, 2024; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- WGS:
  SRR27708453 (NextSeq 2000, 9.1M pairs in all; same BioSample) in PRJNA767328: [233] (published 2022, before the runs' release in 2024), [234]
- Compare with GCA_037356155.1 (Contig, strain=D9; the reads' own BioSample).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).
- Note: chemistry: median read Q14.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Vdah**: *Verticillium dahliae* (Sordariomycetes; group A). Isolate LPS.15,VdLP.15, SAMN29352335. Genome 34.9 Mb (median of assemblies), 8 chromosomes; genetic code 1.

- Nanopore, 2.64 Gb (76x, mean read 7.1 kb), chemistry `NA`, median read Q14.1:
  SRR19960351 (MinION, 2022; same BioSample) in PRJNA852609: no paper found (searched by hand too)
- WGS:
  SRR19859713 (NextSeq 550, 5.2M pairs in all; same BioSample) in PRJNA852609: no paper found (searched by hand too)
- Compare with GCA_000952015.1 (Complete Genome, strain=VdLs.17; the species' reference, another strain).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Verticillium*).
- Note: chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-37

WGS; 5 species of 35 to 35.3 Mb; 15.2 GB to download. Hi-C libraries: none.

**Atub**: *Aspergillus tubingensis* (Eurotiomycetes; group A). Isolate WU-2223L, SAMD00216538. Genome 35.1 Mb (median of assemblies), 8 chromosomes; genetic code 1.

- Nanopore, 8.75 Gb (249x, mean read 18.5 kb), chemistry `r9`, median read Q10.7:
  DRR231532 (MinION, 2020; same BioSample) in PRJDB9560: [246]
- WGS:
  DRR231531 (HiSeq X Ten, 19.1M pairs in all; same BioSample) in PRJDB9560: [246]
- Compare with GCA_013340325.1 (Scaffold, strain=WU-2223L; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Fmon**: *Fonsecaea monophora* (Eurotiomycetes; group A). Isolate Brain abscess,CPRSRMC-02, SAMN44105308. Genome 35.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.12 Gb (145x, mean read 1.8 kb), chemistry `NA`, median read Q13.1:
  SRR31067135 (PromethION, 2024; same BioSample) in PRJNA1170878: [247] (likely)
- WGS:
  SRR31067136 (Illumina NovaSeq 6000, 22.0M pairs in all; same BioSample) in PRJNA1170878: [247] (likely)
- Compare with GCA_001642475.1 (Contig, strain=CBS 269.37; the species' reference, another strain).
- BUSCO `chaetothyriales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Eurotiomycetes*).
- Note: chemistry: median read Q13.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Gsmi**: *Gnomoniopsis smithogilvyi* (Sordariomycetes; group A). Isolate IMI 355082, SAMN30184414. Genome 35.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.83 Gb (52x, mean read 2.7 kb), chemistry `r9`, median read Q9.4:
  SRR20982451 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964713 (Illumina NovaSeq 6000, 16.8M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027946515.1 (Scaffold, strain=IMI 355082; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

**Pdes**: *Pseudogymnoascus destructans* (Leotiomycetes; group A). Isolate Gd293,Pd-1, SAMN38447659. Genome 35.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.14 Gb (202x, mean read 9.2 kb), chemistry `r9`, median read Q12.5:
  SRR30476775 (GridION, 2025; same BioSample) in PRJNA862744: [228]
- WGS:
  SRR30476787 (Illumina HiSeq X, 186.6M pairs in all; same BioSample) in PRJNA862744: [228]
- Compare with GCA_001641265.1 (Scaffold, strain=20631-21; the species' reference, another strain).
- BUSCO `leotiomycetes_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Leotiomycetes*).

**Popse**: *Podospora pseudocomata* (Sordariomycetes; group A). Isolate CBS 415.72m, SAMN17076439. Genome 35.0 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 0.98 Gb (28x, mean read 7.8 kb), chemistry `r9`, median read Q9.7:
  SRR13295149 (MinION, 2022; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- WGS:
  SRR13251622 (HiSeq X Ten, 15.6M pairs in all; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- Compare with GCA_035222375.1 (Chromosome, strain=CBS 415.72m; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-38

WGS; 5 species of 34.8 to 35.7 Mb; 16 GB to download. Hi-C libraries: none.

**Cnic**: *Cercospora nicotianae* (Dothideomycetes; group A). Isolate 1110, SAMN22220407. Genome 35.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.89 Gb (223x, mean read 3.2 kb), chemistry `r9`, median read Q11.3:
  SRR21047347 (PromethION, 2022; same BioSample) in PRJNA770472: [248]
- WGS:
  SRR16555325 (Illumina HiSeq 2000, 41.6M pairs in all; same BioSample) in PRJNA770472: [248]
- Compare with GCA_029490675.1 (Contig, strain=1110; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Mpse**: *Madurella pseudomycetomatis (nom. inval.)* (Sordariomycetes; group A). Isolate IFM 46460, SAMD01597199. Genome 35.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.47 Gb (238x, mean read 6.1 kb), chemistry `r9`, median read Q11.7:
  DRR704014 (PromethION, 2025; same BioSample) in PRJDB35632: [249]
- WGS:
  DRR704015 (Illumina NovaSeq 6000, 44.6M pairs in all; same BioSample) in PRJDB35632: [249]
- Compare with GCA_059726095.1 (Scaffold, strain=IFM 46460; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**Ppse**: *Podospora pseudoanserina* (Sordariomycetes; group A). Isolate CBS 124.78, SAMN17076437. Genome 34.8 Mb; genetic code 1.

- Nanopore, 2.34 Gb (67x, mean read 2.1 kb), chemistry `r9`, median read Q7.9:
  SRR13295151 (MinION, 2022; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- WGS:
  SRR13292321 (NextSeq 500, 10.2M pairs in all; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- Compare with GCA_035222485.1 (Chromosome, strain=CBS 124.78; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**Ptak**: *Purpureocillium takamizusanense* (Sordariomycetes; group A). Isolate PT3, SAMN22138285. Genome 35.6 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 4.01 Gb (113x, mean read 10.0 kb), chemistry `r9`, median read Q12.5:
  SRR16282003 (PromethION, 2022; same BioSample) in PRJNA685267: [250]
- WGS:
  SRR16282004 (Illumina HiSeq X, 22.2M pairs in all; same BioSample) in PRJNA685267: [250]
- Compare with GCA_022605165.1 (Complete Genome, strain=PT3; the reads' own BioSample).
- BUSCO `ophiocordycipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**SchiSpPSN970As**: *Schizothecium sp. PSN970A-sp2* (Sordariomycetes; group A). Isolate PSN970A-sp2, SAMN45420762. Genome 35.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 11.90 Gb (333x, mean read 14.8 kb), chemistry `r9`, median read Q12.1:
  SRR34720088 (MinION, 2026; same BioSample) in PRJNA1190690: [222], [223]
- WGS:
  SRR32228431 (Illumina NovaSeq 6000, 9.9M pairs in all; same BioSample) in PRJNA1190690: [222], [223]
- Compare with GCA_050709455.2 (Contig, strain=PSN970A-sp2; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-39

WGS; 5 species of 34.6 to 36.4 Mb; 14.1 GB to download. Hi-C libraries: none.

**CephSpMUT6686**: *Cephalotrichum sp. MUT 6686* (Sordariomycetes; group A and B). Isolate MUT 6686, SAMN29205113. Genome 35.9 Mb (genus median); genetic code 1.

- Nanopore, 9.67 Gb (269x, mean read 3.8 kb), chemistry `r9`, median read Q12.6:
  SRR24201608 (MinION, 2024; same BioSample) in PRJNA850907: [251] (published 2020, before the runs' release in 2024), [252] (published 2021, before the runs' release in 2024)
- WGS:
  SRR24201535 (Illumina NovaSeq 6000, 12.8M pairs in all; same BioSample) in PRJNA850907: [251] (published 2020, before the runs' release in 2024), [252] (published 2021, before the runs' release in 2024)
- No assembly of the species in NCBI to compare with.
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).
- Note: genome size the genus' median: no assembly of the species.

**Dker**: *Didymella keratinophila* (Dothideomycetes; group A). Isolate no strain given, SAMEA118333353. Genome 36.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.76 Gb (49x, mean read 6.7 kb), chemistry `NA`, median read Q14.6:
  ERR15004453 (GridION, 2025; same BioSample) in PRJEB89409: [144]
- WGS:
  ERR15004469 (Illumina MiSeq, 11.5M pairs in all; same BioSample) in PRJEB89409: [144]
- Compare with GCA_011058865.1 (Scaffold, strain=9M1; the species' reference, another strain).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: chemistry: median read Q14.6: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**MycoSpx**: *Mycogone sp.* (Sordariomycetes; group A). Isolate X01501, SAMN53074391. Genome 36.4 Mb (genus median); genetic code 1.

- Nanopore, 5.84 Gb (161x, mean read 7.3 kb), chemistry `r10`, median read Q17.2:
  SRR37338217 (PromethION, 2026; same BioSample) in PRJNA1357037: [253]
- WGS:
  SRR37338219 (Illumina NovaSeq 6000, 32.0M pairs in all; same BioSample) in PRJNA1357037: [253]
- Compare with GCA_059052505.1 (Complete Genome, strain=X01501; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).
- Note: assembled already, as Mycogone sp. X01501 (GCA_059052505.1): not a species without a genome; genome size the genus' median: no assembly of the species.

**Ngae**: *Nothophaeocryptopus gaeumannii* (Dothideomycetes; group A). Isolate Lineage 2, SAMN35053422. Genome 35.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.66 Gb (47x, mean read 3.3 kb), chemistry `r9`, median read Q10.9:
  SRR26369462 (MinION, 2023; same BioSample) in PRJNA971752: [254]
- WGS:
  SRR26363294 (HiSeq X Five, 3.5M pairs in all; same BioSample) in PRJNA971752: [254]
- Compare with GCA_031771865.1 (Contig, strain=Lineage 2; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pans**: *Podospora anserina* (Sordariomycetes; group A). Isolate Wa137-, SAMN15214446. Genome 34.6 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 1.91 Gb (55x, mean read 5.8 kb), chemistry `r9`, median read Q9.0:
  SRR12004668 (MinION, 2021; same BioSample) in PRJNA523441: [224] (published 2019, before the runs' release in 2021), [225]; also cited by [226]
- WGS:
  SRR12004669 (HiSeq X Ten, 19.8M pairs in all; same BioSample) in PRJNA523441: [224] (published 2019, before the runs' release in 2021), [225]; also cited by [226]
- Compare with GCA_017654855.1 (Chromosome, strain=Wa137-; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-40

WGS; 5 species of 36.1 to 36.5 Mb; 15.7 GB to download. Hi-C libraries: none.

**Cbet**: *Cercospora beticola* (Dothideomycetes; group A). Isolate no strain given, SAMEA114518436. Genome 36.1 Mb, 12 chromosomes; genetic code 1.

- Nanopore, 3.62 Gb (100x, mean read 25.0 kb), chemistry `NA`, median read Q13.2:
  ERR12245485, ERR12245486 (MinION, 2023; same BioSample) in PRJEB66134: [255]
- WGS:
  ERR12318420 (Illumina NovaSeq 6000, 20.4M pairs in all; same BioSample) in PRJEB66134: [255]
- Compare with GCA_963585935.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: chemistry: median read Q13.2: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Ccol**: *Clathrus columnatus* (Agaricomycetes; group A). Isolate MO-923, SAMD00407029. Genome 36.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.30 Gb (227x, mean read 7.5 kb), chemistry `r9`, median read Q11.9:
  DRR321376 (MinION, 2021; same BioSample) in PRJDB12304: [256]
- WGS:
  DRR321375 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJDB12304: [256]
- Compare with GCA_020884735.1 (Contig, na; the reads' own BioSample).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricomycetes*).

**Fgra**: *Fusarium graminearum* (Sordariomycetes; group A). Isolate KSU23522, SAMN36176680. Genome 36.5 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 4.79 Gb (131x, mean read 23.5 kb), chemistry `r9`, median read Q8.6:
  SRR25602141 (MinION, 2023; same BioSample) in PRJNA989623: [257]
- WGS:
  SRR25491027 (Illumina HiSeq 2500, 3.6M pairs in all; same BioSample) in PRJNA989623: [257]
- Compare with GCA_037213105.1 (Complete Genome, strain=KSU23522; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium graminearum*).

**Mmaj**: *Microdochium majus* (Sordariomycetes; group A). Isolate 231095, SAMN50278048. Genome 36.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 14.11 Gb (387x, mean read 10.3 kb), chemistry `r9`, median read Q12.5:
  SRR34788127 (PromethION, 2025; same BioSample) in PRJNA1298527: [258]
- WGS:
  SRR34788129 (Illumina NovaSeq 6000, 21.2M pairs in all; same BioSample) in PRJNA1298527: [258]
- Compare with GCA_977970195.2 (Contig, na; the species' reference, another strain).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

**Podpseu**: *Podospora pseudopauciseta* (Sordariomycetes; group A). Isolate CBS 411.78, SAMN17076438. Genome 36.1 Mb; genetic code 1.

- Nanopore, 1.45 Gb (40x, mean read 5.0 kb), chemistry `r9`, median read Q8.1:
  SRR13295150 (MinION, 2022; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- WGS:
  SRR13251621 (HiSeq X Ten, 22.3M pairs in all; same BioSample) in PRJNA685103: [238]; also cited by [226], [239]
- Compare with GCA_035222475.1 (Chromosome, strain=CBS 411.78; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-41

WGS; 5 species of 36.6 to 37 Mb; 17.1 GB to download. Hi-C libraries: none.

**Cban**: *Cladophialophora bantiana* (Eurotiomycetes; group A). Isolate Brain abscess,CPPAIIMS, SAMN44105307. Genome 36.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.76 Gb (267x, mean read 5.2 kb), chemistry `NA`, median read Q13.7:
  SRR31045224 (PromethION, 2024; same BioSample) in PRJNA1170874: [247] (likely)
- WGS:
  SRR31045225 (Illumina NovaSeq 6000, 9.8M pairs in all; same BioSample) in PRJNA1170874: [247] (likely)
- Compare with GCA_000835475.1 (Scaffold, strain=CBS 173.52; the species' reference, another strain).
- BUSCO `chaetothyriales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Eurotiomycetes*).
- Note: chemistry: median read Q13.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Fcer**: *Fusarium cerealis* (Sordariomycetes; group A). Isolate SVA13, SAMN43259498. Genome 36.7 Mb, 4 chromosomes; genetic code 1.

- Nanopore, 4.06 Gb (111x, mean read 1.0 kb), chemistry `r10`, median read Q20.0:
  SRR30298282 (PromethION, 2026; same BioSample) in PRJNA1149785: no paper found (searched by hand too)
- WGS:
  SRR30298281 (Illumina NovaSeq 6000, 7.2M pairs in all; same BioSample) in PRJNA1149785: no paper found (searched by hand too)
- Compare with GCA_054574715.1 (Contig, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium sambucinum species complex*).

**Lpro**: *Lomentospora prolificans* (Sordariomycetes; group A). Isolate 90853, SAMN32950827. Genome 36.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.42 Gb (148x, mean read 1.6 kb), chemistry `NA`, median read Q15.0:
  SRR23262664 (MinION, 2023; same BioSample) in PRJNA929059: [259]
- WGS:
  SRR23262663 (Illumina MiSeq, 5.6M pairs in all; same BioSample) in PRJNA929059: [259]
- Compare with GCA_029532625.1 (Contig, strain=90853; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).
- Note: chemistry: median read Q15.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Mniv**: *Microdochium nivale* (Sordariomycetes; group A). Isolate 231047, SAMN50278051. Genome 37.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.30 Gb (278x, mean read 15.5 kb), chemistry `r9`, median read Q10.7:
  SRR34788126 (PromethION, 2025; same BioSample) in PRJNA1298527: [258]
- WGS:
  SRR34788128 (Illumina NovaSeq 6000, 31.1M pairs in all; same BioSample) in PRJNA1298527: [258]
- Compare with GCA_977970205.2 (Contig, na; the species' reference, another strain).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

**SchiSpGE2024q**: *Schizothecium sp. GE-2024q* (Sordariomycetes; group A). Isolate PSN1057-sp8, SAMN45420760. Genome 36.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.32 Gb (91x, mean read 5.5 kb), chemistry `r9`, median read Q11.1:
  SRR34720089 (MinION, 2026; same BioSample) in PRJNA1190690: [222], [223]
- WGS:
  SRR32228433 (Illumina NovaSeq 6000, 5.2M pairs in all; same BioSample) in PRJNA1190690: [222], [223]
- Compare with GCA_050753405.2 (Contig, strain=PSN1057-sp8; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

### w-42

WGS; 5 species of 37.1 to 38.1 Mb; 15.8 GB to download. Hi-C libraries: none.

**Aluc**: *Aspergillus luchuensis* (Eurotiomycetes; group A). Isolate IFO 4308, SAMD00269936. Genome 37.3 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 12.24 Gb (328x, mean read 7.3 kb), chemistry `r9`, median read Q9.8:
  DRR262016 (MinION, 2021; same BioSample) in PRJDB10968: [260] (published 2011, before the runs' release in 2021)
- WGS:
  DRR262015 (Illumina NovaSeq 6000, 21.1M pairs in all; same BioSample) in PRJDB10968: [260] (published 2011, before the runs' release in 2021)
- Compare with GCA_016861625.1 (Complete Genome, strain=IFO 4308; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Dsap**: *Diplodia sapinea* (Dothideomycetes; group A). Isolate CMW 39103, SAMN47441466. Genome 38.1 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 1.74 Gb (46x, mean read 19.8 kb), chemistry `r9`, median read Q10.9:
  SRR32830895 (MinION, 2025; same BioSample) in PRJNA1240814: [261]
- WGS:
  SRR32830896 (Illumina HiSeq 2000, 3.9M pairs in all; same BioSample) in PRJNA1240814: [261]
- Compare with GCA_000729945.1 (Scaffold, strain=CMW39103; the same strain).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Epus**: *Endocarpon pusillum* (Eurotiomycetes; group A). Isolate EPUS1.4, SAMN13290186. Genome 37.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.99 Gb (53x, mean read 2.4 kb), chemistry `r9`, median read Q11.0:
  SRR12537854, SRR12538039 (MinION, 2020; same BioSample) in PRJNA589713: [262]
- WGS:
  SRR12527637 (Illumina MiSeq, 17.7M pairs in all; same BioSample) in PRJNA589713: [262]
- Compare with GCA_014607435.1 (Scaffold, strain=EPUS1.4; the reads' own BioSample).
- BUSCO `eurotiomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Eurotiomycetes*).

**Mbru**: *Metarhizium brunneum* (Sordariomycetes; group A). Isolate 4556, SAMN14166897. Genome 37.8 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 7.45 Gb (197x, mean read 3.7 kb), chemistry `r9`, median read Q12.8:
  SRR11149707 (MinION, 2020; same BioSample) in PRJNA608152: [263]; also cited by [264], [265], [266]
- WGS:
  SRR11149706 (Illumina NovaSeq 6000, 16.6M pairs in all; same BioSample) in PRJNA608152: [263]; also cited by [264], [265], [266]
- Compare with GCA_013426205.1 (Complete Genome, strain=4556; the same strain).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Tcap**: *Trichoderma capillare* (Sordariomycetes; group B). Isolate KC2-2, SAMN46819328. Genome 37.4 Mb (genus median); genetic code 1.

- Nanopore, 1.67 Gb (45x, mean read 4.0 kb), chemistry `r10`, median read Q22.0:
  SRR32343826 (PromethION, 2025; same BioSample) in PRJNA1101532: [267]
- WGS:
  SRR32684198 (Illumina NovaSeq 6000, 40.9M pairs in all; **another strain**) in PRJNA1101532: [267]
- No assembly of the species in NCBI to compare with.
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).
- Note: wgs from another strain: it polishes with that strain's variants; genome size the genus' median: no assembly of the species.

### w-43

WGS; 5 species of 37.9 to 39.1 Mb; 17.6 GB to download. Hi-C libraries: none.

**Aory**: *Aspergillus oryzae* (Eurotiomycetes; group A). Isolate 14160, SAMN18496102. Genome 37.9 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 2.59 Gb (68x, mean read 6.3 kb), chemistry `r9`, median read Q11.0:
  SRR14131342 (GridION, 2021; same BioSample) in PRJNA717291: [268]
- WGS:
  SRR14158760 (Illumina HiSeq 1500, 21.9M pairs in all; same BioSample) in PRJNA717291: [268]
- Compare with GCA_019097755.1 (Contig, strain=14160; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus oryzae*).

**Etyp**: *Epichloe typhina* (Sordariomycetes; group A). Isolate Nfe76, SAMN28647652. Genome 38.3 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 7.01 Gb (183x, mean read 12.0 kb), chemistry `r9`, median read Q12.7:
  SRR19391243 (MinION, 2022; same BioSample) in PRJNA842091: no paper found (searched by hand too); related: [269]
- WGS:
  SRR19391242 (Illumina NovaSeq 6000, 5.3M pairs in all; same BioSample) in PRJNA842091: no paper found (searched by hand too); related: [269]
- Compare with GCA_030389615.1 (Complete Genome, strain=Nfe76; the reads' own BioSample).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Psem**: *Psilocybe semilanceata* (Agaricomycetes; group A). Isolate 141588727_JJPSEM-M_A1_3, SAMN37293870. Genome 38.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.44 Gb (89x, mean read 4.5 kb), chemistry `r9`, median read Q12.9:
  SRR25920759 (PromethION, 2023; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR25920760 (Illumina NovaSeq 6000, 26.6M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207485.1 (Contig, strain=141588727_JJPSEM-M_A1_3; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

**PseuSpx**: *Pseudopithomyces sp.* (Dothideomycetes; group A and B). Isolate no strain given, SAMEA118333352. Genome 39.1 Mb (genus median); genetic code 1.

- Nanopore, 1.54 Gb (39x, mean read 6.6 kb), chemistry `NA`, median read Q14.8:
  ERR15004452 (GridION, 2025; same BioSample) in PRJEB89409: [144]
- WGS:
  ERR15004468 (Illumina MiSeq, 11.0M pairs in all; same BioSample) in PRJEB89409: [144]
- No assembly of the species in NCBI to compare with.
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Tgam**: *Trichoderma gamsii* (Sordariomycetes; group A). Isolate YZU-TG1, SAMN60885376. Genome 38.5 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 6.29 Gb (163x, mean read 2.0 kb), chemistry `r10`, median read Q24.1:
  SRR40502363 (PromethION, 2026; same BioSample) in PRJNA1478471: no paper found (searched by hand too)
- WGS:
  SRR40502362 (DNBSEQ-T7, 18.4M pairs in all; same BioSample) in PRJNA1478471: no paper found (searched by hand too)
- Compare with GCA_060224215.1 (Complete Genome, strain=YZU-TG1; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### w-44

WGS; 5 species of 38.8 to 39.5 Mb; 17.8 GB to download. Hi-C libraries: none.

**Apse**: *Aspergillus pseudotamarii* (Eurotiomycetes; group A). Isolate NRRL 25517, SAMN33800017. Genome 38.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.53 Gb (117x, mean read 6.1 kb), chemistry `r9`, median read Q11.1:
  SRR24076250 (MinION, 2023; same BioSample) in PRJNA945946: [272]
- WGS:
  SRR24076251 (NextSeq 500, 8.5M pairs in all; same BioSample) in PRJNA945946: [272]
- Compare with GCA_030324235.1 (Contig, strain=NRRL 25517; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Dvar**: *Didymosphaeria variabile* (Dothideomycetes; group A). Isolate IMI 356815, SAMN30184419. Genome 39.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.03 Gb (229x, mean read 3.6 kb), chemistry `r9`, median read Q10.0:
  SRR20982447 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964703 (Illumina NovaSeq 6000, 31.5M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027946475.1 (Contig, strain=IMI 356815; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Hohi**: *Histoplasma ohiense* (Eurotiomycetes; group A). Isolate G217B-UCSF2, SAMN45515106. Genome 39.4 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 6.31 Gb (160x, mean read 3.6 kb), chemistry `r10`, median read Q15.1:
  SRR32027809 (GridION, 2025; same BioSample) in PRJNA1196489: [84]
- WGS:
  SRR32027810 (Illumina NovaSeq X Plus, 11.4M pairs in all; same BioSample) in PRJNA1196489: [84]
- Compare with GCA_051312685.1 (Complete Genome, strain=G217B-UCSF2; the reads' own BioSample).
- BUSCO `ajellomycetaceae_odb12`; BRAKER3 with AUGUSTUS's `histoplasma_capsulatum` (shares *Histoplasma*).

**Hsem**: *Hypomyces semicircularis* (Sordariomycetes; group A). Isolate X01500, SAMN53074392. Genome 39.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.33 Gb (160x, mean read 10.9 kb), chemistry `r10`, median read Q15.2:
  SRR37338216 (PromethION, 2026; same BioSample) in PRJNA1357037: [253]
- WGS:
  SRR37338218 (Illumina NovaSeq 6000, 31.4M pairs in all; same BioSample) in PRJNA1357037: [253]
- Compare with GCA_054127075.1 (Contig, strain=X01500; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Tdis**: *Thelonectria discophora* (Sordariomycetes; group A). Isolate no strain given, SAMEA8990552. Genome 39.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.69 Gb (171x, mean read 3.6 kb), chemistry `r9`, median read Q11.0:
  ERR6348192 (MinION, 2021; same BioSample) in PRJEB46500: [240] (published 2015, before the runs' release in 2021), [241] (published 2018, before the runs' release in 2021); also cited by [242], [243]
- WGS:
  ERR6348187 (Illumina NovaSeq 6000, 39.8M pairs in all; same BioSample) in PRJEB46500: [240] (published 2015, before the runs' release in 2021), [241] (published 2018, before the runs' release in 2021); also cited by [242], [243]
- Compare with GCA_911649645.1 (Contig, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Nectriaceae*).

### w-45

WGS; 5 species of 38.6 to 39.7 Mb; 15.4 GB to download. Hi-C libraries: none.

**Apar**: *Aspergillus parasiticus* (Eurotiomycetes; group A). Isolate MRI410, SAMN28100224. Genome 38.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.87 Gb (23x, mean read 2.3 kb), chemistry `r9`, median read Q12.4:
  SRR21684352 (MinION, 2023; same BioSample) in PRJNA835319: [273]
- WGS:
  SRR21684353 (Illumina MiSeq, 26.9M pairs in all; same BioSample) in PRJNA835319: [273]
- Compare with GCA_028505765.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Mfah**: *Madurella fahalii* (Sordariomycetes; group A). Isolate IFM 68171, SAMD00817542. Genome 39.6 Mb (median of assemblies), 7 chromosomes; genetic code 1.

- Nanopore, 4.97 Gb (125x, mean read 7.5 kb), chemistry `r9`, median read Q12.9:
  DRR594086 (PromethION, 2024; same BioSample) in PRJDB18757: [274]
- WGS:
  DRR594085 (Illumina NovaSeq 6000, 37.5M pairs in all; same BioSample) in PRJDB18757: [274]
- Compare with GCA_045866475.1 (Contig, strain=IFM 68171; the reads' own BioSample).
- BUSCO `sordariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariales*).

**Pdal**: *Penicillium daleae* (Eurotiomycetes; group A). Isolate NBP-49626, SAMN38601131. Genome 39.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.93 Gb (200x, mean read 19.8 kb), chemistry `r9`, median read Q10.6:
  SRR27030884 (PromethION, 2023; same BioSample) in PRJNA1047957: [275]
- WGS:
  SRR27030883 (MGISEQ-2000RS, 11.8M pairs in all; same BioSample) in PRJNA1047957: [275]
- Compare with GCA_028827525.1 (Contig, strain=IBT 16125; the species' reference, another strain).
- BUSCO `penicillium_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillaceae*).

**Saur**: *Scedosporium aurantiacum* (Sordariomycetes; group A). Isolate SCHI0087.S.42, SAMN50505848. Genome 39.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.03 Gb (26x, mean read 1.9 kb), chemistry `r10`, median read Q18.6:
  SRR35200021 (MinION, 2025; same BioSample) in PRJNA1177213: no paper found (searched by hand too)
- WGS:
  SRR34917876 (Illumina NovaSeq X, 8.3M pairs in all; same BioSample) in PRJNA1177213: no paper found (searched by hand too)
- Compare with GCA_059467255.1 (Contig, strain=SCHI0087.S.42; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).

**Ztri**: *Zymoseptoria tritici* (Dothideomycetes; group A). Isolate WAI321, SAMN04216883. Genome 39.7 Mb, 20 chromosomes; genetic code 1.

- Nanopore, 2.90 Gb (73x, mean read 17.1 kb), chemistry `r9`, median read Q8.6:
  SRR11413026 (MinION, 2021; same BioSample) in PRJNA604047: [276]
- WGS:
  SRR2834988 (Illumina HiSeq 2000, 10.2M pairs in all; same BioSample) in PRJNA299857: [277], [278]
- Compare with GCA_019443865.1 (Complete Genome, strain=WAI321; the reads' own BioSample).
- BUSCO `mycosphaerellaceae_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

### w-46

WGS; 5 species of 37.8 to 40.7 Mb; 17 GB to download. Hi-C libraries: none.

**Aafl**: *Aspergillus aflatoxiformans* (Eurotiomycetes; group A). Isolate NRRL A-11612, SAMN52020138. Genome 37.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 11.18 Gb (296x, mean read 4.1 kb), chemistry `r9`, median read Q8.8:
  SRR35688806 (MinION, 2026; same BioSample) in PRJNA1335783: no paper found (searched by hand too)
- WGS:
  SRR35688805 (NextSeq 500, 11.0M pairs in all; same BioSample) in PRJNA1335783: no paper found (searched by hand too)
- Compare with GCA_037043995.1 (Contig, strain=LH_A394; the species' reference, another strain).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_oryzae` (shares *Aspergillus subgen. Circumdati*).

**Hinv**: *Hypoxylon invadens* (Sordariomycetes; group A and B). Isolate MUCL 54175, SAMN40965754. Genome 40.6 Mb (genus median); genetic code 1.

- Nanopore, 6.74 Gb (166x, mean read 19.2 kb), chemistry `NA`, median read Q14.9:
  SRR28678073 (GridION, 2025; same BioSample) in PRJNA1100272: no paper found (searched by hand too)
- WGS:
  SRR28678072 (Illumina MiSeq, 1.1M pairs in all; same BioSample) in PRJNA1100272: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Msuc**: *Metapochonia suchlasporia* (Sordariomycetes; group A and B). Isolate UFC004, SAMN56835146. Genome 40.5 Mb (genus median); genetic code 1.

- Nanopore, 24.64 Gb (608x, mean read 3.0 kb), chemistry `r9`, median read Q11.9:
  SRR37896956 (PromethION, 2026; same BioSample) in PRJNA1446861: no paper found (searched by hand too)
- WGS:
  SRR37895606 (Illumina NovaSeq 6000, 35.2M pairs in all; same BioSample) in PRJNA1446861: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).
- Note: genome size the genus' median: no assembly of the species.

**Rsol**: *Rhizoctonia solani* (Agaricomycetes; group A). Isolate AG-1 IA_D138, SAMD00800454. Genome 40.7 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 1.78 Gb (44x, mean read 11.1 kb), chemistry `NA`, median read Q14.4:
  DRR582539 (GridION, 2024; same BioSample) in PRJDB18472: no paper found (searched by hand too)
- WGS:
  DRR582538 (DNBSEQ-G400, 18.4M pairs in all; same BioSample) in PRJDB18472: no paper found (searched by hand too)
- Compare with GCA_045866225.1 (Contig, strain=AG-1 IA_D138; the reads' own BioSample).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).
- Note: chemistry: median read Q14.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Tafr**: *Trichoderma afroharzianum* (Sordariomycetes; group A). Isolate no strain given, SAMEA122081566. Genome 40.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 11.57 Gb (284x, mean read 1.4 kb), chemistry `r10`, median read Q17.7:
  ERR16958198 (PromethION, 2026; same BioSample) in PRJEB110856: no paper found (searched by hand too)
- WGS:
  ERR16958202 (Illumina NovaSeq 6000, 29.7M pairs in all; same BioSample) in PRJEB110856: no paper found (searched by hand too)
- Compare with GCA_982375315.1 (Contig, na; the reads' own BioSample).
- BUSCO `hypocreaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### w-47

WGS; 5 species of 40.6 to 42.8 Mb; 16.6 GB to download. Hi-C libraries: none.

**Arab**: *Ascochyta rabiei* (Dothideomycetes; group A). Isolate ArSYR0001, SAMN46168097. Genome 40.8 Mb, 22 chromosomes; genetic code 1.

- Nanopore, 9.09 Gb (223x, mean read 12.3 kb), chemistry `r9`, median read Q12.7:
  SRR31967346 (PromethION, 2026; same BioSample) in PRJNA1206790: no paper found (searched by hand too)
- WGS:
  SRR31967317 (DNBSEQ-T7, 15.3M pairs in all; same BioSample) in PRJNA1206790: no paper found (searched by hand too)
- Compare with GCA_059792585.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Heri**: *Hericium erinaceus* (Agaricomycetes; group A). Isolate BCRC 35669, SAMN53867182. Genome 41.2 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 14.98 Gb (364x, mean read 5.3 kb), chemistry `r10`, median read Q19.0:
  SRR37879207 (GridION, 2026; same BioSample) in PRJNA1379243: [279]
- WGS:
  SRR37879208 (Illumina NovaSeq X, 6.5M pairs in all; same BioSample) in PRJNA1379243: [279]
- Compare with GCA_055473455.1 (Contig, strain=BCRC 35669; the reads' own BioSample).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).

**Hygui**: *Hypoxylon guilanense* (Sordariomycetes; group A and B). Isolate MUCL 57726, SAMN40968807. Genome 40.6 Mb (genus median); genetic code 1.

- Nanopore, 8.95 Gb (221x, mean read 21.4 kb), chemistry `r10`, median read Q15.1:
  SRR28702656 (GridION, 2025; same BioSample) in PRJNA1100442: [280] (published 2020, before the runs' release in 2025)
- WGS:
  SRR28702657 (Illumina MiSeq, 1.1M pairs in all; same BioSample) in PRJNA1100442: [280] (published 2020, before the runs' release in 2025)
- No assembly of the species in NCBI to compare with.
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).
- Note: genome size the genus' median: no assembly of the species.

**KalmSpIMI36720**: *Kalmusia sp. IMI 367209* (Dothideomycetes; group A). Isolate IMI 367209, SAMN30184427. Genome 42.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.26 Gb (30x, mean read 3.4 kb), chemistry `r9`, median read Q9.7:
  SRR20982445 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964708 (Illumina NovaSeq 6000, 32.0M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027946365.1 (Contig, strain=IMI 367209; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Nfag**: *Neonectria faginata* (Sordariomycetes; group A). Isolate MES1 34.1.1, SAMN36438367. Genome 42.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.25 Gb (77x, mean read 3.4 kb), chemistry `r9`, median read Q9.6:
  SRR25321312 (MinION, 2023; same BioSample) in PRJNA994555: [281]; also cited by [282]
- WGS:
  SRR25321311 (Illumina HiSeq 2500, 16.8M pairs in all; same BioSample) in PRJNA994555: [281]; also cited by [282]
- Compare with GCA_030864175.1 (Contig, strain=MES1 34.1.1; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Nectriaceae*).

### w-48

WGS; 5 species of 42.8 to 43.8 Mb; 17.6 GB to download. Hi-C libraries: none.

**Ffuj**: *Fusarium fujikuroi* (Sordariomycetes; group A). Isolate NRRL 66429,missing, SAMN37789587. Genome 43.8 Mb, 12 chromosomes; genetic code 1.

- Nanopore, 2.10 Gb (48x, mean read 5.7 kb), chemistry `r10`, median read Q19.5:
  SRR38916266 (GridION, 2026; same BioSample) in PRJNA1027381: no paper found (searched by hand too)
- WGS:
  SRR38916341 (Illumina NovaSeq 6000, 20.5M pairs in all; same BioSample) in PRJNA1027381: no paper found (searched by hand too)
- Compare with GCA_059698525.1 (Scaffold, strain=NRRL 66429; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**Mmar**: *Marquandomyces marquandii* (Sordariomycetes; group A). Isolate EHU_M60, SAMN36274215. Genome 42.8 Mb, 8 chromosomes; genetic code 1.

- Nanopore, 30.29 Gb (708x, mean read 11.2 kb), chemistry `r9`, median read Q6.1:
  SRR25117425 (GridION, 2025; same BioSample) in PRJNA990752: [215]
- WGS:
  SRR25117426 (Illumina MiSeq, 4.6M pairs in all; same BioSample) in PRJNA990752: [215]
- Compare with GCA_051623235.1 (Contig, strain=EHU_M60; the reads' own BioSample).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Mrob**: *Metarhizium robertsii* (Sordariomycetes; group A). Isolate KVL12-38, SAMN37404241. Genome 43.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.84 Gb (113x, mean read 5.8 kb), chemistry `r9`, median read Q5.4:
  SRR26068543 (MinION, 2024; same BioSample) in PRJNA1017668: [283], [284]
- WGS:
  SRR26068557 (NextSeq 2000, 9.7M pairs in all; same BioSample) in PRJNA1017668: [283], [284]
- Compare with GCA_037177765.1 (Chromosome, strain=KVL12-38 (F19); the species' reference, another strain).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Rarr**: *Rhizopus arrhizus* (Mucoromycetes; group A). Isolate CBS 329.47, SAMN59277218. Genome 43.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.28 Gb (30x, mean read 4.3 kb), chemistry `NA`, median read Q13.7:
  SRR38428937 (MinION, 2026; same BioSample) in PRJNA1463150: [197]
- WGS:
  SRR38428940 (NextSeq 2000, 28.2M pairs in all; same BioSample) in PRJNA1463150: [197]
- Compare with GCA_058380225.1 (Contig, strain=CBS 329.47; the reads' own BioSample).
- BUSCO `mucorales_odb12`; BRAKER3 with AUGUSTUS's `rhizopus_oryzae` (shares *Rhizopus arrhizus*).
- Note: chemistry: median read Q13.7: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Sapi**: *Scedosporium apiospermum* (Sordariomycetes; group A). Isolate 17-90028250, SAMN48578033. Genome 43.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 14.21 Gb (325x, mean read 7.6 kb), chemistry `r10`, median read Q18.6:
  SRR34896683 (PromethION, 2025; same BioSample) in PRJNA1249256: [285]
- WGS:
  SRR34896681 (Illumina HiSeq 2500, 20.4M pairs in all; same BioSample) in PRJNA1249256: [285]
- Compare with GCA_052249755.1 (Scaffold, strain=17-90028250; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreomycetidae*).

### w-49

WGS; 5 species of 44.2 to 44.6 Mb; 20.5 GB to download. Hi-C libraries: none.

**Asub**: *Agaricus subrufescens* (Agaricomycetes; group A). Isolate ABL 49, SAMN32877721. Genome 44.5 Mb, 13 chromosomes; genetic code 1.

- Nanopore, 11.34 Gb (255x, mean read 2.3 kb), chemistry `r9`, median read Q11.5:
  SRR23198183 (GridION, 2023; same BioSample) in PRJNA926637: [286]
- WGS:
  SRR23198184 (Illumina HiSeq 2000, 11.6M pairs in all; same BioSample) in PRJNA926637: [286]
- Compare with GCA_029945375.1 (Chromosome, strain=ABL 49; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

**Fpro**: *Fusarium proliferatum* (Sordariomycetes; group A). Isolate FPI024, SAMN44114359. Genome 44.2 Mb (median of assemblies), 12 chromosomes; genetic code 1.

- Nanopore, 9.22 Gb (209x, mean read 4.5 kb), chemistry `NA`, median read Q13.6:
  SRR31408080 (GridION, 2025; same BioSample) in PRJNA1170920: [287]
- WGS:
  SRR31408079 (NextSeq 2000, 17.2M pairs in all; same BioSample) in PRJNA1170920: [287]
- Compare with GCA_058129285.1 (Complete Genome, strain=FPI024; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: chemistry: median read Q13.6: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**More**: *Marasmius oreades* (Agaricomycetes; group A). Isolate 43W17d,W dikaryon, SAMN28462648. Genome 44.3 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 8.77 Gb (198x, mean read 20.6 kb), chemistry `r9`, median read Q11.9:
  SRR19239455 (PromethION, 2022; same BioSample) in PRJNA838774: [288]
- WGS:
  SRR19239464 (Illumina NovaSeq 6000, 15.4M pairs in all; same BioSample) in PRJNA838774: [288]
- Compare with GCA_018924745.1 (Chromosome, na; the species' reference, another strain).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricales*).

**Pgri**: *Pyricularia grisea* (Sordariomycetes; group A). Isolate no strain given, SAMEA110153378. Genome 44.6 Mb; genetic code 1.

- Nanopore, 4.67 Gb (105x, mean read 23.5 kb), chemistry `NA`, median read Q13.0:
  ERR9866257 (PromethION, 2022; same BioSample) in PRJEB53658: [289]
- WGS:
  ERR9883755 (Illumina NovaSeq 6000, 14.3M pairs in all; same BioSample) in PRJEB53658: [289]
- Compare with GCA_944989265.1 (Contig, na; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `magnaporthe_grisea` (shares *Pyricularia grisea*).
- Note: chemistry: median read Q13.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**VentSpKMAF11**: *Venturiaceae sp. KMAF11* (Dothideomycetes; group A). Isolate KMAF11, SAMN26938950. Genome 44.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.23 Gb (141x, mean read 4.6 kb), chemistry `r9`, median read Q12.2:
  SRR21229120 (GridION, 2022; same BioSample) in PRJNA819870: [290]
- WGS:
  SRR21229121 (HiSeq X Ten, 17.4M pairs in all; same BioSample) in PRJNA819870: [290]
- Compare with GCA_023078705.1 (Contig, strain=KMAF11; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

### w-50

WGS; 5 species of 44 to 45.8 Mb; 19.4 GB to download. Hi-C libraries: none.

**Asvic**: *Ascochyta viciae-villosae* (Dothideomycetes; group A). Isolate ONG-16-641, SAMN10462184. Genome 45.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.87 Gb (84x, mean read 11.0 kb), chemistry `r9`, median read Q30.0:
  SRR36824401 (MinION, 2026; same BioSample) in PRJNA506523: no paper found (searched by hand too); related: [291]
- WGS:
  SRR8271207 (NextSeq 500, 8.4M pairs in all; same BioSample) in PRJNA506523: no paper found (searched by hand too); related: [291]
- Compare with GCA_004335205.2 (Contig, strain=ONG-16-641; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Fmus**: *Fusarium musae* (Sordariomycetes; group A). Isolate F31, SAMN18537367. Genome 44.0 Mb, 12 chromosomes; genetic code 1.

- Nanopore, 10.50 Gb (239x, mean read 4.9 kb), chemistry `r9`, median read Q10.4:
  SRR14117444 (MinION, 2025; same BioSample) in PRJNA718489: [292] (published 2021, before the runs' release in 2025)
- WGS:
  SRR14117445 (Illumina MiSeq, 11.8M pairs in all; same BioSample) in PRJNA718489: [292] (published 2021, before the runs' release in 2025)
- Compare with GCA_019915245.1 (Chromosome, strain=F31; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**Frim**: *Fulvifomes rimosus* (Agaricomycetes; group A). Isolate YAFMF0818, SAMN45132838. Genome 45.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.93 Gb (130x, mean read 16.9 kb), chemistry `r9`, median read Q9.2:
  SRR40900728 (PromethION, 2026; same BioSample) in PRJNA1193126: no paper found (searched by hand too)
- WGS:
  SRR38819123 (Illumina NovaSeq 6000, 16.0M pairs in all; same BioSample) in PRJNA1193126: no paper found (searched by hand too)
- Compare with GCA_048987155.1 (Contig, strain=YAFMF0818; the reads' own BioSample).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).

**Htex**: *Hypoxylon texense* (Sordariomycetes; group A). Isolate DSM 107933, SAMN40295347. Genome 45.1 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 12.54 Gb (278x, mean read 13.9 kb), chemistry `r10`, median read Q15.8:
  SRR28370049 (GridION, 2024; same BioSample) in PRJNA1085193: [293] (published 2019, before the runs' release in 2024)
- WGS:
  SRR28370050 (Illumina MiSeq, 5.7M pairs in all; same BioSample) in PRJNA1085193: [293] (published 2019, before the runs' release in 2024)
- Compare with GCA_051132625.1 (Complete Genome, strain=DSM 107933; the reads' own BioSample).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

**Veff**: *Venturia effusa* (Dothideomycetes; group A). Isolate albino, SAMN12143997. Genome 45.2 Mb, 20 chromosomes; genetic code 1.

- Nanopore, 9.61 Gb (213x, mean read 9.7 kb), chemistry `r9`, median read Q9.8:
  SRR10007634 (MinION, 2019; same BioSample) in PRJNA551043: [294]
- WGS:
  SRR10007635 (Illumina MiSeq, 12.9M pairs in all; same BioSample) in PRJNA551043: [294]
- Compare with GCA_007735645.1 (Complete Genome, strain=albino; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

### w-51

WGS; 5 species of 43.9 to 47.5 Mb; 19 GB to download. Hi-C libraries: none.

**Ebro**: *Epichloe bromicola* (Sordariomycetes; group A). Isolate Nfe1,missing, SAMN28686637. Genome 46.1 Mb, 7 chromosomes; genetic code 1.

- Nanopore, 10.53 Gb (228x, mean read 9.3 kb), chemistry `r9`, median read Q11.6:
  SRR19423230 (MinION, 2022; same BioSample) in PRJNA842763: [269]
- WGS:
  SRR19423229 (Illumina NovaSeq 6000, 3.1M pairs in all; same BioSample) in PRJNA842763: [269]
- Compare with GCA_023658445.1 (Complete Genome, strain=Nfe1; the reads' own BioSample).
- BUSCO `clavicipitaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

**Fpoa**: *Fusarium poae* (Sordariomycetes; group A). Isolate DAOMC 252244, SAMN13054494. Genome 43.9 Mb, 6 chromosomes; genetic code 1.

- Nanopore, 7.13 Gb (163x, mean read 21.2 kb), chemistry `r9`, median read Q11.0:
  SRR13483968 (MinION, 2021; same BioSample) in PRJNA578270: [295]; also cited by [296]
- WGS:
  SRR13023856 (NextSeq 550, 16.0M pairs in all; same BioSample) in PRJNA578270: [295]; also cited by [296]
- Compare with GCA_019609905.1 (Chromosome, strain=DAOMC 252244; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium sambucinum species complex*).

**Gmul**: *Ganoderma multipileum* (Agaricomycetes; group A). Isolate CCMJ5131, SAMN26942472. Genome 46.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.40 Gb (203x, mean read 19.3 kb), chemistry `r9`, median read Q12.2:
  SRR19348986 (PromethION, 2022; same BioSample) in PRJNA747759: [18] (likely)
- WGS:
  SRR19350617 (HiSeq X Ten, 24.1M pairs in all; same BioSample) in PRJNA747759: [18] (likely)
- Compare with GCA_000338015.2 (Contig, strain=BCRC 37180; the species' reference, another strain).
- BUSCO `polyporaceae_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Polyporales*).

**Pcya**: *Psilocybe cyanescens* (Agaricomycetes; group A). Isolate K(M)189047 & K(M)234895, SAMN63518119. Genome 47.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.72 Gb (36x, mean read 4.2 kb), chemistry `r9`, median read Q30.0:
  SRR40845269 (MinION, 2026; same BioSample) in PRJNA1534994: [297] (likely) (published 2018, before the runs' release in 2026)
- WGS:
  SRR40845272 (Illumina HiSeq 2500, 81.5M pairs in all; same BioSample) in PRJNA1534994: [297] (likely) (published 2018, before the runs' release in 2026)
- Compare with GCA_002938375.1 (Scaffold, strain=2631; the species' reference, another strain).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Psco**: *Peroneutypa scoparia* (Sordariomycetes; group A). Isolate Styx10C100m-05, SAMN43984119. Genome 47.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.53 Gb (96x, mean read 23.7 kb), chemistry `NA`, median read Q13.9:
  SRR30935106 (PromethION, 2024; same BioSample) in PRJNA1167006: [168]
- WGS:
  SRR30935107 (Illumina NovaSeq 6000, 15.9M pairs in all; same BioSample) in PRJNA1167006: [168]
- Compare with GCA_043791975.1 (Contig, strain=Styx10C100m-05; the reads' own BioSample).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).
- Note: chemistry: median read Q13.9: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-52

WGS; 5 species of 46.9 to 48.8 Mb; 19.2 GB to download. Hi-C libraries: none.

**Fmet**: *Fusarium metavorans* (Sordariomycetes; group A). Isolate NRRL 28019, SAMN41840730. Genome 46.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.89 Gb (189x, mean read 9.6 kb), chemistry `r9`, median read Q11.0:
  SRR29424490 (GridION, 2026; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251468 (HiSeq X Ten, 11.3M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- Compare with GCA_001633045.1 (Scaffold, strain=FSSC_6; the species' reference, another strain).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**Hwer**: *Hortaea werneckii* (Dothideomycetes; group A). Isolate EXF-562, SAMEA122093281. Genome 48.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.83 Gb (38x, mean read 8.4 kb), chemistry `r10`, median read Q20.1:
  ERR16979062, ERR16979955 (PromethION, 2026; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- WGS:
  ERR16980635 (Illumina NovaSeq X, 49.2M pairs in all; same BioSample) in PRJEB111122: no paper found (searched by hand too)
- Compare with GCA_982436745.1 (Contig, strain=EXF-562; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**PeroSp2Styx25C**: *Peroneutypa sp. 2 Styx25C100m-44* (Sordariomycetes; group A). Isolate Styx25C100m-44, SAMN43984135. Genome 47.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 12.52 Gb (263x, mean read 5.7 kb), chemistry `r10`, median read Q19.0:
  SRR30935108 (PromethION, 2024; same BioSample) in PRJNA1167011: [168]
- WGS:
  SRR30935109 (Illumina NovaSeq 6000, 17.7M pairs in all; same BioSample) in PRJNA1167011: [168]
- Compare with GCA_043791935.1 (Contig, strain=Styx25C100m-44; the reads' own BioSample).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

**Pmal**: *Psilocybe maluti* (Agaricomycetes; group A). Isolate 494175_JJUP-M_B1_3, SAMN39911971. Genome 48.8 Mb (genus median); genetic code 1.

- Nanopore, 4.21 Gb (86x, mean read 4.1 kb), chemistry `r9`, median read Q12.4:
  SRR27945396 (PromethION, 2024; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR27945397 (Illumina NovaSeq 6000, 24.1M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207425.1 (Contig, strain=494175_JJUP-M_B1_3; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).
- Note: assembled already, as Psilocybe sp. 'gandalfiana' (GCA_040207425.1): not a species without a genome; genome size the genus' median: no assembly of the species.

**Srug**: *Stropharia rugosoannulata* (Agaricomycetes; group A). Isolate QGU27, SAMN29425542. Genome 47.6 Mb, 13 chromosomes; genetic code 1.

- Nanopore, 8.63 Gb (181x, mean read 17.3 kb), chemistry `r9`, median read Q9.4:
  SRR19905491 (PromethION, 2023; same BioSample) in PRJNA854204: [298]
- WGS:
  SRR19905492 (Illumina NovaSeq 6000, 15.6M pairs in all; same BioSample) in PRJNA854204: [298]
- Compare with GCA_028532985.1 (Contig, strain=QGU27; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

### w-53

WGS; 6 species of 46.7 to 56.1 Mb; 24.1 GB to download. Hi-C libraries: none.

**Cfio**: *Colletotrichum fioriniae* (Sordariomycetes; group A). Isolate IMI 355084, SAMN30184415. Genome 50.0 Mb (median of assemblies), 10 chromosomes; genetic code 1.

- Nanopore, 1.05 Gb (21x, mean read 2.4 kb), chemistry `r9`, median read Q10.1:
  SRR20982450 (MinION, 2023; same BioSample) in PRJNA786750: [219]
- WGS:
  SRR20964707 (Illumina NovaSeq 6000, 35.3M pairs in all; same BioSample) in PRJNA786750: [219]
- Compare with GCA_027942845.1 (Scaffold, strain=IMI 355084; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).

**Facu**: *Fusarium acuminatum* (Sordariomycetes; group A). Isolate 1A, SAMN36316693. Genome 46.7 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 10.35 Gb (222x, mean read 7.8 kb), chemistry `r9`, median read Q12.0:
  SRR28596185 (PromethION, 2024; same BioSample) in PRJNA991756: [299]
- WGS:
  SRR28596184 (Illumina NovaSeq 6000, 51.2M pairs in all; same BioSample) in PRJNA991756: [299]
- Compare with GCA_038181435.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**HyalSpY32026**: *Hyalorbilia sp. Y3-2026* (Orbiliomycetes; group A and B). Isolate Y3, SAMN62072301. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 2.87 Gb (51x, mean read 10.0 kb), chemistry `r10`, median read Q18.5:
  SRR40287822, SRR40287823 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287824 (NextSeq 2000, 17.8M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**Mexi**: *Morchella eximia* (Pezizomycetes; group A). Isolate 2015-9hao, SAMN15053149. Genome 50.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.29 Gb (146x, mean read 21.6 kb), chemistry `r9`, median read Q9.5:
  SRR11908118 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908096 (Illumina HiSeq 4000, 16.4M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713935.1 (Contig, strain=2015-9hao; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Mpha**: *Macrophomina phaseolina* (Dothideomycetes; group A). Isolate mp053, SAMN17156268. Genome 49.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.88 Gb (78x, mean read 4.9 kb), chemistry `r9`, median read Q6.5:
  SRR24001679 (MinION, 2023; same BioSample) in PRJNA687837: [300]
- WGS:
  SRR24001669 (Illumina MiSeq, 5.1M pairs in all; same BioSample) in PRJNA687837: [300]
- Compare with GCA_020875535.1 (Contig, strain=mp053; the reads' own BioSample).
- BUSCO `dothideomycetes_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Pruw**: *Parahypoxylon ruwenzoriense* (Sordariomycetes; group A). Isolate MUCL 51392, SAMN40980065. Genome 50.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.31 Gb (186x, mean read 5.6 kb), chemistry `r10`, median read Q15.0:
  SRR28704422 (GridION, 2025; same BioSample) in PRJNA1100786: [301] (published 2023, before the runs' release in 2025)
- WGS:
  SRR28704423 (Illumina MiSeq, 1.8M pairs in all; same BioSample) in PRJNA1100786: [301] (published 2023, before the runs' release in 2025)
- Compare with GCA_051403495.1 (Contig, strain=MUCL 51392; the reads' own BioSample).
- BUSCO `xylariales_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetes*).

### w-54

WGS; 6 species of 49.5 to 56.1 Mb; 23.8 GB to download. Hi-C libraries: none.

**Avic**: *Ascochyta viciae* (Dothideomycetes; group A). Isolate FOR-16-616, SAMN10462183. Genome 50.1 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.26 Gb (205x, mean read 8.3 kb), chemistry `r10`, median read Q23.8:
  SRR36824813 (MinION, 2026; same BioSample) in PRJNA506521: no paper found (searched by hand too)
- WGS:
  SRR8271206 (NextSeq 500, 11.2M pairs in all; same BioSample) in PRJNA506521: no paper found (searched by hand too)
- Compare with GCA_004335155.2 (Contig, strain=FOR-16-616; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**Fker**: *Fusarium keratoplasticum* (Sordariomycetes; group A). Isolate NRRL 31165, SAMN40298416. Genome 49.5 Mb, 15 chromosomes; genetic code 1.

- Nanopore, 0.92 Gb (19x, mean read 6.8 kb), chemistry `r9`, median read Q8.1:
  SRR28257152 (GridION, 2024; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251463 (HiSeq X Ten, 53.9M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- Compare with GCA_025433545.1 (Chromosome, na; the species' reference, another strain).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**HyalSpY42026**: *Hyalorbilia sp. Y4-2026* (Orbiliomycetes; group A and B). Isolate Y4, SAMN62072302. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 8.39 Gb (149x, mean read 9.3 kb), chemistry `r10`, median read Q18.7:
  SRR40287817 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287820 (NextSeq 2000, 18.4M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2016103**: *Morchella sp. 2016-103* (Pezizomycetes; group A). Isolate 2016-103, SAMN15053150. Genome 50.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.91 Gb (157x, mean read 19.2 kb), chemistry `r9`, median read Q8.3:
  SRR11908117 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908095 (Illumina HiSeq 4000, 15.4M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713925.1 (Contig, strain=2016-103; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Nhom**: *Niebla homalea* (Lecanoromycetes; group A). Isolate fmnib47, SAMN18190989. Genome 50.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.74 Gb (34x, mean read 12.2 kb), chemistry `r9`, median read Q13.2:
  SRR14653144 (GridION, 2021; same BioSample) in PRJNA707213: [302]
- WGS:
  SRR14653145 (Illumina MiSeq, 2.3M pairs in all; same BioSample) in PRJNA707213: [302]
- Compare with GCA_019925105.1 (Contig, strain=fmnib47; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).
- Note: a lichen-forming fungus: a thallus' DNA holds its photobiont's and bacteria's.

**Prav**: *Pulveroboletus ravenelii* (Agaricomycetes; group A). Isolate no strain given, SAMN25289627. Genome 50.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 27.74 Gb (547x, mean read 1.2 kb), chemistry `NA`, median read Q13.6:
  SRR17775245 (GridION, 2022; same BioSample) in PRJNA801009: [303]
- WGS:
  SRR17775244 (HiSeq X Ten, 17.6M pairs in all; same BioSample) in PRJNA801009: [303]
- Compare with GCA_038090235.1 (Scaffold, strain=NY2072397; the species' reference, another strain).
- BUSCO `boletales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricomycetidae*).
- Note: chemistry: median read Q13.6: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### w-55

WGS; 6 species of 46.7 to 56.1 Mb; 26.9 GB to download. Hi-C libraries: none.

**Daus**: *Diaporthe australafricana* (Sordariomycetes; group A). Isolate CBS 135771, SAMN40589631. Genome 50.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.75 Gb (152x, mean read 18.3 kb), chemistry `r9`, median read Q10.3:
  SRR29120074 (MinION, 2024; same BioSample) in PRJNA1091203: [304]
- WGS:
  SRR29120077 (Illumina NovaSeq 6000, 41.5M pairs in all; same BioSample) in PRJNA1091203: [304]
- Compare with GCA_039880735.1 (Contig, strain=CBS 135771; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

**Dcor**: *Diplocarpon coronariae* (Leotiomycetes; group A). Isolate no strain given, SAMEA115544767. Genome 50.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.49 Gb (167x, mean read 1.8 kb), chemistry `NA`, median read Q14.0:
  ERR13132913 (MinION, 2024; same BioSample) in PRJEB75488: [305]
- WGS:
  ERR13132912 (Illumina NovaSeq 6000, 40.7M pairs in all; same BioSample) in PRJEB75488: [305]
- Compare with GCA_964058965.1 (Contig, na; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).
- Note: chemistry: median read Q14.0: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Fsin**: *Fusarium sinense* (Sordariomycetes; group A and B). Isolate no strain given, SAMEA123430972. Genome 46.7 Mb (genus median); genetic code 1.

- Nanopore, 16.46 Gb (352x, mean read 9.4 kb), chemistry `r10`, median read Q19.0:
  ERR17857707 (PromethION, 2026; same BioSample) in PRJEB124715: no paper found (searched by hand too)
- WGS:
  ERR17853091 (Illumina NovaSeq 6000, 34.3M pairs in all; same BioSample) in PRJEB124715: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: genome size the genus' median: no assembly of the species.

**HyalSpY122026**: *Hyalorbilia sp. Y12-2026* (Orbiliomycetes; group A and B). Isolate Y12, SAMN62072296. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 5.36 Gb (95x, mean read 8.2 kb), chemistry `r10`, median read Q19.1:
  SRR40287844, SRR40287845 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287847 (NextSeq 2000, 21.2M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp201657**: *Morchella sp. 2016-57* (Pezizomycetes; group A). Isolate 2016-57, SAMN15053152. Genome 50.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.09 Gb (140x, mean read 21.1 kb), chemistry `r9`, median read Q8.2:
  SRR11908115 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908145 (Illumina HiSeq 4000, 18.5M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713875.1 (Contig, strain=2016-57; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**ParaSpXJ0827**: *Paramyrothecium sp. XJ0827* (Sordariomycetes; group A). Isolate XJ0827, SAMN22237467. Genome 51.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 20.10 Gb (388x, mean read 7.2 kb), chemistry `r9`, median read Q10.1:
  SRR16889719 (MinION, 2021; same BioSample) in PRJNA770833: [306]
- WGS:
  SRR16889720 (Illumina NovaSeq 6000, 20.0M pairs in all; same BioSample) in PRJNA770833: [306]
- Compare with GCA_020881915.1 (Contig, strain=XJ0827; the reads' own BioSample).
- BUSCO `hypocreales_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Hypocreales*).

### w-56

WGS; 5 species of 46.7 to 57 Mb; 21.1 GB to download. Hi-C libraries: none.

**Cele**: *Colletotrichum eleusines* (Sordariomycetes; group A). Isolate NJC-16, SAMN16552423. Genome 53.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.69 Gb (106x, mean read 11.2 kb), chemistry `r9`, median read Q30.0:
  SRR12898614 (PromethION, 2020; same BioSample) in PRJNA671855: [307]
- WGS:
  SRR12898615 (Illumina NovaSeq 6000, 24.2M pairs in all; same BioSample) in PRJNA671855: [307]
- Compare with GCA_016807845.1 (Contig, strain=NJC-16; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**Dcuc**: *Diaporthe cucurbitae* (Sordariomycetes; group A and B). Isolate DAOMC 42078, SAMN43138235. Genome 57.0 Mb (genus median); genetic code 1.

- Nanopore, 4.17 Gb (73x, mean read 1.0 kb), chemistry `NA`, median read Q14.8:
  SRR30316866 (MinION, 2026; same BioSample) in PRJNA1146910: no paper found (searched by hand too)
- WGS:
  SRR30316865 (Illumina NovaSeq 6000, 81.0M pairs in all; same BioSample) in PRJNA1146910: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).
- Note: genome size the genus' median: no assembly of the species; chemistry: median read Q14.8: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Fpet**: *Fusarium petroliphilum* (Sordariomycetes; group A and B). Isolate NRRL 46706, SAMN41840729. Genome 46.7 Mb (genus median); genetic code 1.

- Nanopore, 8.27 Gb (177x, mean read 3.6 kb), chemistry `r9`, median read Q10.5:
  SRR29424265 (GridION, 2026; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251471 (HiSeq X Ten, 22.3M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: genome size the genus' median: no assembly of the species.

**HyalSpY92026**: *Hyalorbilia sp. Y9-2026* (Orbiliomycetes; group A and B). Isolate Y9, SAMN62072293. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 3.52 Gb (63x, mean read 10.3 kb), chemistry `r10`, median read Q18.8:
  SRR40287857, SRR40287858 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287859 (NextSeq 2000, 16.3M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2015shan**: *Morchella sp. 2015-shanyang* (Pezizomycetes; group A). Isolate 2015-shanyang, SAMN15053155. Genome 51.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.36 Gb (104x, mean read 17.9 kb), chemistry `r9`, median read Q9.3:
  SRR11908111 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908112 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713795.1 (Contig, strain=2015-shanyang; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### w-57

WGS; 4 species of 53.9 to 56.1 Mb; 19.1 GB to download. Hi-C libraries: none.

**Clin**: *Colletotrichum lini* (Sordariomycetes; group A). Isolate 655-1, SAMN44405816. Genome 54.7 Mb, 14 chromosomes; genetic code 1.

- Nanopore, 7.01 Gb (128x, mean read 8.3 kb), chemistry `r10`, median read Q17.2:
  SRR31093096 (PromethION, 2024; same BioSample) in PRJNA929545: [308]; also cited by [309], [310], [311]
- WGS:
  SRR31093095 (Illumina NovaSeq 6000, 17.0M pairs in all; same BioSample) in PRJNA929545: [308]; also cited by [309], [310], [311]
- Compare with GCA_059492005.2 (Complete Genome, strain=655-1; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).

**Fneo**: *Fusarium neocosmosporiellum* (Sordariomycetes; group A). Isolate CA18-1, SAMN42940702. Genome 54.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 18.96 Gb (351x, mean read 13.1 kb), chemistry `r10`, median read Q15.3:
  SRR32419391 (PromethION, 2025; same BioSample) in PRJNA1142430: [312]
- WGS:
  SRR32419392 (Illumina NovaSeq X Plus, 9.2M pairs in all; same BioSample) in PRJNA1142430: [312]
- Compare with GCA_041296245.1 (Contig, strain=CA18-1; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**HyalSpY12026**: *Hyalorbilia sp. Y1-2026* (Orbiliomycetes; group A and B). Isolate Y1, SAMN62072299. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 3.72 Gb (66x, mean read 9.0 kb), chemistry `r10`, median read Q18.8:
  SRR40287830, SRR40287831 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287833 (NextSeq 2000, 13.5M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2018W22B**: *Morchella sp. 2018-W22B* (Pezizomycetes; group A). Isolate 2018-W22B, SAMN15053162. Genome 53.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.93 Gb (147x, mean read 22.2 kb), chemistry `r9`, median read Q9.2:
  SRR11908104 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908163 (Illumina HiSeq 4000, 22.2M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713675.1 (Contig, strain=2018-W22B; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### w-58

WGS; 3 species of 55 to 56.1 Mb; 14.7 GB to download. Hi-C libraries: none.

**HyalSpY22026**: *Hyalorbilia sp. Y2-2026* (Orbiliomycetes; group A and B). Isolate Y2, SAMN62072300. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 10.09 Gb (180x, mean read 8.7 kb), chemistry `r10`, median read Q18.5:
  SRR40287826 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287828 (NextSeq 2000, 14.6M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp201641**: *Morchella sp. 2016-41* (Pezizomycetes; group A). Isolate 2016-41, SAMN15053153. Genome 55.3 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.38 Gb (115x, mean read 14.7 kb), chemistry `r9`, median read Q8.3:
  SRR11908114 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908134 (Illumina HiSeq 4000, 18.9M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713855.1 (Contig, strain=2016-41; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Shir**: *Stereum hirsutum* (Agaricomycetes; group A). Isolate KIB_S, SAMN46497316. Genome 55.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 9.63 Gb (175x, mean read 13.6 kb), chemistry `r9`, median read Q9.9:
  SRR32187783 (PromethION, 2026; same BioSample) in PRJNA1217794: no paper found (searched by hand too)
- WGS:
  SRR32187761 (Illumina HiSeq 4000, 17.6M pairs in all; same BioSample) in PRJNA1217794: no paper found (searched by hand too)
- Compare with GCA_062016387.1 (Contig, strain=KIB_S; the reads' own BioSample).
- BUSCO `agaricomycetes_odb12`; BRAKER3 with AUGUSTUS's `phanerochaete_chrysosporium` (shares *Agaricomycetes incertae sedis*).

### w-59

WGS; 5 species of 46.7 to 65.9 Mb; 22.9 GB to download. Hi-C libraries: none.

**Alat**: *Aspergillus latus* (Eurotiomycetes; group A). Isolate 1908, SAMN35882357. Genome 64.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.77 Gb (74x, mean read 21.6 kb), chemistry `r9`, median read Q10.3:
  SRR25010848 (PromethION, 2024; same BioSample) in PRJNA987017: [206]
- WGS:
  SRR25010867 (Illumina NovaSeq 6000, 20.0M pairs in all; same BioSample) in PRJNA987017: [206]
- Compare with GCA_041684675.1 (Scaffold, na; the reads' own BioSample).
- BUSCO `aspergillus_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Aspergillus*).

**Flic**: *Fusarium lichenicola* (Sordariomycetes; group A and B). Isolate NRRL 28030, SAMN41840728. Genome 46.7 Mb (genus median); genetic code 1.

- Nanopore, 5.59 Gb (120x, mean read 3.7 kb), chemistry `r9`, median read Q10.5:
  SRR29417810 (GridION, 2026; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251467 (HiSeq X Ten, 11.0M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: genome size the genus' median: no assembly of the species.

**HyalSpY142026**: *Hyalorbilia sp. Y14-2026* (Orbiliomycetes; group A and B). Isolate Y14, SAMN62072298. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 4.59 Gb (82x, mean read 8.8 kb), chemistry `r10`, median read Q18.3:
  SRR40287835, SRR40287836 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287837 (NextSeq 2000, 16.0M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2015Win8**: *Morchella sp. 2015-Win8* (Pezizomycetes; group A). Isolate 2015-Win8, SAMN15053154. Genome 50.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.94 Gb (158x, mean read 17.2 kb), chemistry `r9`, median read Q8.4:
  SRR11908113 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908123 (Illumina HiSeq 4000, 14.2M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713845.1 (Contig, strain=2015-Win8; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Mten**: *Marasmius tenuissimus* (Agaricomycetes; group A). Isolate MS-2, SAMN39967829. Genome 65.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 1.59 Gb (24x, mean read 2.5 kb), chemistry `r9`, median read Q9.8:
  SRR27991390 (MinION, 2024; same BioSample) in PRJNA1077360: [313]
- WGS:
  SRR27991391 (Illumina HiSeq 2000, 37.5M pairs in all; same BioSample) in PRJNA1077360: [313]
- Compare with GCA_040207205.1 (Scaffold, strain=MS-2; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricales*).

### w-60

WGS; 5 species of 46.7 to 64 Mb; 24.8 GB to download. Hi-C libraries: none.

**Dvac**: *Diaporthe vaccinii* (Sordariomycetes; group A). Isolate CBS 118571, SAMN40589633. Genome 63.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.86 Gb (124x, mean read 15.3 kb), chemistry `r9`, median read Q11.3:
  SRR29094102 (MinION, 2024; same BioSample) in PRJNA1091205: [314]
- WGS:
  SRR29094105 (Illumina NovaSeq 6000, 46.3M pairs in all; same BioSample) in PRJNA1091205: [314]
- Compare with GCA_039880775.1 (Scaffold, strain=CBS 118571; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

**Fwal**: *Fusarium waltergamsii* (Sordariomycetes; group A and B). Isolate NRRL 43502, SAMN41840727. Genome 46.7 Mb (genus median); genetic code 1.

- Nanopore, 9.30 Gb (199x, mean read 9.5 kb), chemistry `r9`, median read Q11.1:
  SRR29424584 (GridION, 2026; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251465 (HiSeq X Ten, 14.4M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: genome size the genus' median: no assembly of the species.

**HyalSpY132026**: *Hyalorbilia sp. Y13-2026* (Orbiliomycetes; group A and B). Isolate Y13, SAMN62072297. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 3.83 Gb (68x, mean read 9.9 kb), chemistry `r10`, median read Q18.6:
  SRR40287839, SRR40287840 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287841 (NextSeq 2000, 17.9M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**LabuSpR221**: *Laburnicola sp. R22_1* (Dothideomycetes; group A). Isolate R22_1, SAMN10908954. Genome 64.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.27 Gb (129x, mean read 14.4 kb), chemistry `r9`, median read Q12.5:
  SRR13051309 (GridION, 2020; same BioSample) in PRJNA517533: [315], [316]; also cited by [317]
- WGS:
  SRR8569114 (HiSeq X Ten, 16.9M pairs in all; same BioSample) in PRJNA517533: [315], [316]; also cited by [317]
- Compare with GCA_014281115.1 (Contig, strain=R22_1; the reads' own BioSample).
- BUSCO `pleosporales_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *leotiomyceta*).

**MorcSp2018W26**: *Morchella sp. 2018-W26* (Pezizomycetes; group A). Isolate 2018-W26, SAMN15053159. Genome 50.9 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.29 Gb (124x, mean read 22.6 kb), chemistry `r9`, median read Q9.6:
  SRR11908107 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908094 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713715.1 (Contig, strain=2018-W26; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

### w-61

WGS; 5 species of 46.7 to 59.8 Mb; 23.4 GB to download. Hi-C libraries: none.

**Fsut**: *Fusarium suttonianum* (Sordariomycetes; group A and B). Isolate NRRL 28000, SAMN41840731. Genome 46.7 Mb (genus median); genetic code 1.

- Nanopore, 7.06 Gb (151x, mean read 3.8 kb), chemistry `r9`, median read Q10.9:
  SRR29419050 (GridION, 2026; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- WGS:
  SRR30251464 (HiSeq X Ten, 14.0M pairs in all; same BioSample) in PRJNA1085240: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).
- Note: genome size the genus' median: no assembly of the species.

**Gjun**: *Gymnopilus junonius* (Agaricomycetes; group A). Isolate KA18-0872C, SAMN17838281. Genome 59.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.00 Gb (168x, mean read 1.4 kb), chemistry `r9`, median read Q10.4:
  SRR13663570 (GridION, 2021; same BioSample) in PRJNA700711: [318]
- WGS:
  SRR13663571 (HiSeq X Ten, 34.9M pairs in all; same BioSample) in PRJNA700711: [318]
- Compare with GCA_044706945.1 (Contig, strain=20220779; the species' reference, another strain).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

**HyalSpY112026**: *Hyalorbilia sp. Y11-2026* (Orbiliomycetes; group A and B). Isolate Y11, SAMN62072295. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 9.33 Gb (166x, mean read 8.2 kb), chemistry `r10`, median read Q18.8:
  SRR40287848 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287850 (NextSeq 2000, 19.7M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp201672**: *Morchella sp. 2016-72* (Pezizomycetes; group A). Isolate 2016-72, SAMN15053151. Genome 53.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.36 Gb (118x, mean read 19.9 kb), chemistry `r9`, median read Q7.8:
  SRR11908116 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908156 (Illumina HiSeq 4000, 16.2M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713865.1 (Scaffold, strain=2016-72; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Pcae**: *Psilocybe caeruleorhiza* (Agaricomycetes; group A). Isolate 160500191_JJPCAE-M_D4_1, SAMN39911972. Genome 59.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.34 Gb (39x, mean read 4.4 kb), chemistry `r9`, median read Q12.4:
  SRR27945394 (PromethION, 2024; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR27945395 (Illumina NovaSeq 6000, 25.2M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207415.1 (Contig, strain=160500191_JJPCAE-M_D4_1; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

### w-62

WGS; 5 species of 52.7 to 59 Mb; 22.6 GB to download. Hi-C libraries: none.

**Fsol**: *Fusarium solani* (Sordariomycetes; group A). Isolate Cherokee5, SAMN51757445. Genome 52.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 3.68 Gb (70x, mean read 12.2 kb), chemistry `r9`, median read Q11.7:
  SRR35559996 (MinION, 2025; same BioSample) in PRJNA1332687: no paper found (searched by hand too)
- WGS:
  SRR35559997 (Illumina NovaSeq X Plus, 21.1M pairs in all; same BioSample) in PRJNA1332687: no paper found (searched by hand too)
- Compare with GCA_054370135.1 (Contig, na; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**HyalSpY102026**: *Hyalorbilia sp. Y10-2026* (Orbiliomycetes; group A and B). Isolate Y10, SAMN62072294. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 1.37 Gb (24x, mean read 9.1 kb), chemistry `r10`, median read Q18.6:
  SRR40287852, SRR40287853 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287855 (NextSeq 2000, 16.2M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp20149hei**: *Morchella sp. 2014-9hei* (Pezizomycetes; group A). Isolate 2014-9hei, SAMN15053161. Genome 53.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.85 Gb (90x, mean read 22.1 kb), chemistry `r9`, median read Q8.6:
  SRR11908105 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908144 (Illumina HiSeq 4000, 22.0M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713685.1 (Contig, strain=2014-9hei; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Pmah**: *Phomopsis mahothocarpi* (Sordariomycetes; group A). Isolate Z1-1N, SAMN51722493. Genome 59.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 8.49 Gb (144x, mean read 8.7 kb), chemistry `r9`, median read Q11.1:
  SRR35531275 (PromethION, 2025; same BioSample) in PRJNA1331439: no paper found (searched by hand too); related: [319]
- WGS:
  SRR35531276 (Illumina NovaSeq 6000, 178.3M pairs in all; same BioSample) in PRJNA1331439: no paper found (searched by hand too); related: [319]
- Compare with GCA_043640725.1 (Contig, strain=GZU-Y2; the species' reference, another strain).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).

**Pzap**: *Psilocybe zapotecorum* (Agaricomycetes; group A). Isolate 36797577_XRCPCJ01_C1_3, SAMN37305711. Genome 58.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.00 Gb (103x, mean read 4.5 kb), chemistry `r9`, median read Q11.2:
  SRR25932369 (PromethION, 2024; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR25932370 (Illumina NovaSeq 6000, 24.8M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207405.1 (Contig, strain=36797577_XRCPCJ01_C1_3; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

### w-63

WGS; 5 species of 52.8 to 57.8 Mb; 25.5 GB to download. Hi-C libraries: none.

**Cglo**: *Colletotrichum gloeosporioides* (Sordariomycetes; group A). Isolate CgDa01, SAMN24460951. Genome 57.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.55 Gb (131x, mean read 15.6 kb), chemistry `r9`, median read Q8.6:
  SRR17393271 (PromethION, 2022; same BioSample) in PRJNA792738: [320]
- WGS:
  SRR17393272 (Illumina HiSeq 4000, 16.4M pairs in all; same BioSample) in PRJNA792738: [320]
- Compare with GCA_021650765.1 (Contig, strain=CgDa01; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).

**Fnem**: *Fusarium nematophilum* (Sordariomycetes; group A). Isolate Fn10,Oryza.Sativa L. sp. japonica, SAMN44791238. Genome 52.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 10.64 Gb (202x, mean read 9.0 kb), chemistry `r9`, median read Q12.0:
  SRR31420717 (PromethION, 2025; same BioSample) in PRJNA1187452: no paper found (searched by hand too)
- WGS:
  SRR31420716 (Illumina NovaSeq 6000, 15.9M pairs in all; same BioSample) in PRJNA1187452: no paper found (searched by hand too)
- Compare with GCA_054098565.1 (Contig, strain=Fn10; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Fusarium*).

**HyalSpY62026**: *Hyalorbilia sp. Y6-2026* (Orbiliomycetes; group A and B). Isolate Y6, SAMN62072304. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 5.13 Gb (91x, mean read 8.6 kb), chemistry `r10`, median read Q18.5:
  SRR40287808, SRR40287809 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287811 (NextSeq 2000, 15.0M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2018W45**: *Morchella sp. 2018-W45* (Pezizomycetes; group A). Isolate 2018-W45, SAMN15053157. Genome 53.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.22 Gb (79x, mean read 21.2 kb), chemistry `r9`, median read Q9.4:
  SRR11908109 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908098 (Illumina HiSeq 4000, 22.0M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713785.1 (Contig, strain=2018-W45; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Prhi**: *Pezicula rhizophila* (Leotiomycetes; group A). Isolate A1, SAMN62900662. Genome 57.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.27 Gb (109x, mean read 4.2 kb), chemistry `r9`, median read Q11.1:
  SRR40795514 (MinION, 2026; same BioSample) in PRJNA1522593: no paper found (searched by hand too)
- WGS:
  SRR40795515 (Illumina NovaSeq 6000, 14.4M pairs in all; same BioSample) in PRJNA1522593: no paper found (searched by hand too)
- Compare with GCA_062065505.1 (Contig, strain=A1; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).

### w-64

WGS; 3 species of 55.4 to 78 Mb; 15.6 GB to download. Hi-C libraries: none.

**HyalSpY82026**: *Hyalorbilia sp. Y8-2026* (Orbiliomycetes; group A and B). Isolate Y8, SAMN62072292. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 2.54 Gb (45x, mean read 9.8 kb), chemistry `r10`, median read Q18.5:
  SRR40287861, SRR40287862 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287863 (NextSeq 2000, 13.5M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp201650**: *Morchella sp. 2016-50* (Pezizomycetes; group A). Isolate 2016-50, SAMN15053156. Genome 55.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 7.77 Gb (140x, mean read 23.1 kb), chemistry `r9`, median read Q9.2:
  SRR11908110 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908101 (Illumina HiSeq 4000, 16.0M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713775.1 (Contig, strain=2016-50; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Pazu**: *Psilocybe azurescens* (Agaricomycetes; group A). Isolate 36611799_PS01_E1_3, SAMN39911973. Genome 78.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.62 Gb (72x, mean read 4.3 kb), chemistry `r9`, median read Q11.4:
  SRR27945392 (PromethION, 2024; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR27945393 (Illumina NovaSeq 6000, 25.2M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207365.1 (Contig, strain=36611799_PS01_E1_3; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

### w-65

WGS; 3 species of 55.8 to 75.6 Mb; 16.3 GB to download. Hi-C libraries: none.

**HyalSpY72026**: *Hyalorbilia sp. Y7-2026* (Orbiliomycetes; group A and B). Isolate Y7, SAMN62072305. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 4.53 Gb (81x, mean read 8.3 kb), chemistry `r10`, median read Q19.0:
  SRR40287804, SRR40287805 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287806 (NextSeq 2000, 18.5M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2018W38C**: *Morchella sp. 2018-W38C* (Pezizomycetes; group A). Isolate 2018-W38C, SAMN15053160. Genome 55.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.48 Gb (116x, mean read 17.8 kb), chemistry `r9`, median read Q9.2:
  SRR11908106 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908093 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713705.1 (Scaffold, strain=2018-W38C; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**Pall**: *Psilocybe allenii* (Agaricomycetes; group A). Isolate FT_PsAlle-01_psal1, SAMN39911974. Genome 75.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 5.59 Gb (74x, mean read 1.8 kb), chemistry `r9`, median read Q11.2:
  SRR27945390 (MinION, 2024; same BioSample) in PRJNA1013220: [270], [271]
- WGS:
  SRR27945391 (Illumina NovaSeq 6000, 27.6M pairs in all; same BioSample) in PRJNA1013220: [270], [271]
- Compare with GCA_040207355.1 (Contig, strain=FT_PsAlle-01_psal1; the reads' own BioSample).
- BUSCO `agaricales_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Agaricineae*).

### w-66

WGS; 5 species of 56.1 to 62.7 Mb; 23.5 GB to download. Hi-C libraries: none.

**CaloSp1342022**: *Calonectria sp. 134-2022* (Sordariomycetes; group A). Isolate 134-2022, SAMN37997769. Genome 61.8 Mb (median of assemblies); genetic code 1.

- Nanopore, 16.71 Gb (271x, mean read 4.7 kb), chemistry `NA`, median read Q14.4:
  SRR26537596 (MinION, 2025; same BioSample) in PRJNA1032599: [321]
- WGS:
  SRR26537595 (Illumina MiSeq, 9.2M pairs in all; same BioSample) in PRJNA1032599: [321]
- Compare with GCA_049190905.1 (Contig, strain=134-2022; the reads' own BioSample).
- BUSCO `nectriaceae_odb12`; BRAKER3 with AUGUSTUS's `fusarium_graminearum` (shares *Nectriaceae*).
- Note: chemistry: median read Q14.4: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Cech**: *Colletotrichum echinochloae* (Sordariomycetes; group A). Isolate B-48, SAMN16551125. Genome 62.2 Mb (median of assemblies); genetic code 1.

- Nanopore, 6.97 Gb (112x, mean read 11.4 kb), chemistry `r9`, median read Q30.0:
  SRR12904703 (PromethION, 2020; same BioSample) in PRJNA672254: [307]
- WGS:
  SRR12904704 (Illumina NovaSeq 6000, 27.7M pairs in all; same BioSample) in PRJNA672254: [307]
- Compare with GCA_016618095.1 (Contig, strain=B-48; the reads' own BioSample).
- BUSCO `glomerellales_odb12`; BRAKER3 with AUGUSTUS's `verticillium_longisporum1` (shares *Glomerellales*).
- Note: chemistry: no base qualities (every base Q30): R9 assumed, which runs Flye's --nano-raw.

**HyalSpY52026**: *Hyalorbilia sp. Y5-2026* (Orbiliomycetes; group A and B). Isolate Y5, SAMN62072303. Genome 56.1 Mb (genus median); genetic code 1.

- Nanopore, 6.05 Gb (108x, mean read 9.0 kb), chemistry `r10`, median read Q18.9:
  SRR40287813 (PromethION, 2026; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- WGS:
  SRR40287815 (NextSeq 2000, 14.9M pairs in all; same BioSample) in PRJNA1067552: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).
- Note: genome size the genus' median: no assembly of the species.

**MorcSp2018W16**: *Morchella sp. 2018-W16* (Pezizomycetes; group A). Isolate 2018-W16, SAMN15053158. Genome 57.0 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.63 Gb (81x, mean read 20.0 kb), chemistry `r9`, median read Q9.1:
  SRR11908108 (PromethION, 2024; same BioSample) in PRJNA635772: [17]
- WGS:
  SRR11908097 (Illumina HiSeq 4000, 22.1M pairs in all; same BioSample) in PRJNA635772: [17]
- Compare with GCA_024713755.1 (Contig, strain=2018-W16; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `aspergillus_fumigatus` (shares *Pezizomycotina*).

**RhexSpx**: *Rhexocercosporidium sp.* (Leotiomycetes; group A and B). Isolate Me07, SAMN56364276. Genome 62.7 Mb (genus median); genetic code 1.

- Nanopore, 11.54 Gb (184x, mean read 5.0 kb), chemistry `r9`, median read Q11.2:
  SRR37892124 (PromethION, 2026; same BioSample) in PRJNA1433432: no paper found (searched by hand too)
- WGS:
  SRR37515549 (Illumina NovaSeq 6000, 36.8M pairs in all; same BioSample) in PRJNA1433432: no paper found (searched by hand too)
- No assembly of the species in NCBI to compare with.
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).
- Note: genome size the genus' median: no assembly of the species.

### big-hwr-01 (genomes over 100 Mb)

Hi-C, WGS and RNA-seq; 1 species of 122.3 to 122.3 Mb; 15.1 GB to download. Hi-C libraries: hic.

**Ptri**: *Puccinia triticina* (Pucciniomycetes; group A). Isolate Pt76, SAMN18876192. Genome 122.3 Mb, 18 chromosomes, ploidy 2; genetic code 1.

- Nanopore, 12.73 Gb (104x, mean read 18.0 kb), chemistry `r9`, median read Q10.6:
  SRR14386299, SRR19411080 (MinION, 2021; same BioSample) in PRJNA725323: [322], [14]; also cited by [323]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 4.3% of reads, GATCANTC 1.1%):
  SRR14386306 (NextSeq 500, 50.0M pairs in all; same BioSample) in PRJNA725323: [322], [14]; also cited by [323]
- WGS:
  SRR22951834 (Illumina NovaSeq 6000, 251.3M pairs in all; same BioSample) in PRJNA902835: [324]
- RNA-seq:
  SRR14386296, SRR14386297 (Illumina NovaSeq 6000, 41.2M pairs in all; same BioSample) in PRJNA725323: [322], [14]; also cited by [323]
- Compare with GCA_019358815.1 (Chromosome, strain=Pt76; the reads' own BioSample).
- BUSCO `pucciniomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: dikaryotic: its two nuclei's haplotypes both assemble (ploidy 2).

### big-hwr-02 (genomes over 100 Mb)

Hi-C, WGS and RNA-seq; 1 species of 176.2 to 176.2 Mb; 24.3 GB to download. Hi-C libraries: hic.

**Pgra**: *Puccinia graminis* (Pucciniomycetes; group A). Isolate RKQQC, SAMN04516555. Genome 176.2 Mb (median of assemblies), ploidy 2; genetic code 1.

- Nanopore, 17.77 Gb (101x, mean read 4.3 kb), chemistry `r9`, median read Q9.7:
  SRR18170993 (MinION, 2022; same BioSample) in PRJNA313186: [325] (published 2017, before the runs' release in 2022); also cited by [326]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 15.8% of reads, GATCANTC 2.6%):
  SRR18170990 (Illumina HiSeq X, 163.7M pairs in all; same BioSample) in PRJNA313186: [325] (published 2017, before the runs' release in 2022); also cited by [326]
- WGS:
  SRR3212083 (Illumina MiSeq, 23.7M pairs in all; same BioSample) in PRJNA313186: [325]; also cited by [326]
- RNA-seq:
  SRR3233272, SRR3233273 (Illumina HiSeq 2000, 76.3M pairs in all; same BioSample) in PRJNA313195: [327]
- Compare with GCA_002762355.2 (Chromosome, na; the reads' own BioSample).
- BUSCO `pucciniomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: dikaryotic: its two nuclei's haplotypes both assemble (ploidy 2).

### big-hr-01 (genomes over 100 Mb)

Hi-C and RNA-seq; 1 species of 146.8 to 146.8 Mb; 14.7 GB to download. Hi-C libraries: hic.

**Rirr**: *Rhizophagus irregularis* (Glomeromycetes; group A). Isolate C2, SAMN20669907. Genome 146.8 Mb, 32 chromosomes; genetic code 1.

- Nanopore, 26.85 Gb (183x, mean read 2.9 kb), chemistry `r9`, median read Q13.8:
  SRR15539350, SRR15539351, SRR15539352 (MinION, 2021; same BioSample) in PRJNA754762: [328]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 42.2% of reads, GATCANTC 1.5%):
  SRR15461858 (NextSeq 500, 81.7M pairs in all; same BioSample) in PRJNA754762: [328]
- RNA-seq:
  SRR8378652, SRR8378655 (Illumina HiSeq 2500, 36.5M pairs in all; same strain, another study) in PRJNA509102: [329]
- Compare with GCA_020716745.1 (Chromosome, strain=C2; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Fungi incertae sedis*).

### big-h-01 (genomes over 100 Mb)

Hi-C; 1 species of 161.4 to 161.4 Mb; 9.3 GB to download. Hi-C libraries: hic.

**Phor**: *Puccinia hordei* (Pucciniomycetes; group A). Isolate 92WA74, SAMN50263092. Genome 161.4 Mb, 18 chromosomes, ploidy 2; genetic code 1.

- Nanopore, 5.64 Gb (35x, mean read 2.0 kb), chemistry `r10`, median read Q15.1:
  SRR34872489 (MinION, 2025; same BioSample) in PRJNA1298276: [330], [331]
- Hi-C, enzymes `DpnII` (^GATC (DpnII, MboI or Sau3AI): GATCGATC in 32.1% of reads, GATCANTC 3.9%):
  SRR34872505 (Illumina NovaSeq X Plus, 70.4M pairs in all; same BioSample) in PRJNA1298276: [330], [331]
- Compare with GCA_062009418.1 (Chromosome, na; the reads' own BioSample).
- BUSCO `pucciniomycetes_odb12`; BRAKER3 with AUGUSTUS's `coprinus_cinereus` (shares *Basidiomycota*).
- Note: dikaryotic: its two nuclei's haplotypes both assemble (ploidy 2).

### big-w-01 (genomes over 100 Mb)

WGS; 2 species of 157.4 to 342.4 Mb; 42 GB to download. Hi-C libraries: none.

**Aano**: *Anisogramma anomala* (Sordariomycetes; group A). Isolate OR-Ennis-d, SAMN62161100. Genome 342.4 Mb, 9 chromosomes; genetic code 1.

- Nanopore, 49.48 Gb (145x, mean read 7.5 kb), chemistry `NA`, median read Q13.5:
  SRR40127654 (PromethION, 2026; same BioSample) in PRJNA1507296: [332]
- WGS:
  SRR40127653 (Illumina NovaSeq 6000, 100.0M pairs in all; same BioSample) in PRJNA1507296: [332]
- Compare with GCA_062070544.1 (Complete Genome, na; the reads' own BioSample).
- BUSCO `sordariomycetes_odb12`; BRAKER3 with AUGUSTUS's `chaetomium_globosum` (shares *Sordariomycetidae*).
- Note: chemistry: median read Q13.5: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Pxan**: *Podosphaera xanthii* (Leotiomycetes; group A). Isolate YZU573, SAMN32290005. Genome 157.4 Mb (median of assemblies); genetic code 1.

- Nanopore, 21.58 Gb (137x, mean read 6.0 kb), chemistry `r9`, median read Q6.6:
  SRR22858272 (PromethION, 2022; same BioSample) in PRJNA913294: [333]
- WGS:
  SRR22858552 (Illumina NovaSeq 6000, 265.4M pairs in all; same BioSample) in PRJNA913294: [333]
- Compare with GCA_028751805.1 (Contig, strain=YZU573; the reads' own BioSample).
- BUSCO `helotiales_odb12`; BRAKER3 with AUGUSTUS's `botrytis_cinerea` (shares *Helotiales*).

### host-wr-01 (reads likely holding a host's DNA)

WGS and RNA-seq; 1 species of 8.3 to 8.3 Mb; 1.1 GB to download. Hi-C libraries: none.

**PneuSpmacacae**: *Pneumocystis sp. 'macacae'* (Pneumocystomycetes; group A). Isolate P2C, SAMN14906930. Genome 8.3 Mb, 16 chromosomes; genetic code 1.

- Nanopore, 4.31 Gb (521x, mean read 5.0 kb), chemistry `r9`, median read Q9.9:
  SRR11785743 (MinION, 2021; same BioSample) in PRJNA632025: [334]
- WGS:
  SRR11785744 (Illumina HiSeq 4000, 94.5M pairs in all; same BioSample) in PRJNA632025: [334]
- RNA-seq:
  SRR11785742 (Illumina HiSeq 4000, 22.0M pairs in all; same BioSample) in PRJNA632025: [334]
- Compare with GCA_018127085.1 (Chromosome, na; the reads' own BioSample).
- BUSCO `ascomycota_odb12`; BRAKER3 with AUGUSTUS's `pneumocystis` (shares *Pneumocystis*).
- Note: an obligate lung parasite: its reads likely hold its host's DNA.

### host-w-01 (reads likely holding a host's DNA)

WGS; 1 species of 2.5 to 2.5 Mb; 0.2 GB to download. Hi-C libraries: none.

**Ecun**: *Encephalitozoon cuniculi* (Microsporidia; group A). Isolate ATCC 50602, SAMN18099256. Genome 2.5 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 5.81 Gb (2326x, mean read 2.5 kb), chemistry `NA`, median read Q14.3:
  SRR17858634 (MinION, 2023; same BioSample) in PRJNA705735: [335]
- WGS:
  SRR17858635 (Illumina MiniSeq, 3.3M pairs in all; same BioSample) in PRJNA705735: [335]
- Compare with GCA_027571585.1 (Complete Genome, strain=ATCC 50602; the reads' own BioSample).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Encephalitozoon cuniculi*).
- Note: an intracellular parasite: its reads likely hold its host's DNA; chemistry: median read Q14.3: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

### host-w-02 (reads likely holding a host's DNA)

WGS; 2 species of 2.3 to 5.5 Mb; 0.7 GB to download. Hi-C libraries: none.

**Ehel**: *Encephalitozoon hellem* (Microsporidia; group A). Isolate ATCC 50451, SAMN32644749. Genome 2.3 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 4.49 Gb (1996x, mean read 3.3 kb), chemistry `NA`, median read Q14.1:
  SRR23560420 (MinION, 2023; same BioSample) in PRJNA922182: [335]
- WGS:
  SRR23560257 (Illumina MiniSeq, 3.7M pairs in all; same BioSample) in PRJNA922182: [335]
- Compare with GCA_029215505.1 (Complete Genome, strain=ATCC 50451; the reads' own BioSample).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Encephalitozoon*).
- Note: an intracellular parasite: its reads likely hold its host's DNA; chemistry: median read Q14.1: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10).

**Vbom**: *Vairimorpha bombi* (Microsporidia; group A). Isolate VR1, SAMN33864217. Genome 5.5 Mb (median of assemblies); genetic code 1.

- Nanopore, 4.73 Gb (853x, mean read 4.1 kb), chemistry `r9`, median read Q10.8:
  SRR23942012 (MinION, 2023; same BioSample) in PRJNA945438: [336]
- WGS:
  SRR23942010 (Illumina NovaSeq 6000, 21.6M pairs in all; same BioSample) in PRJNA945438: [336]
- Compare with GCA_036780745.1 (Scaffold, strain=VR1; the same strain).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Apansporoblastina*).
- Note: an intracellular parasite: its reads likely hold its host's DNA.

### host-w-03 (reads likely holding a host's DNA)

WGS; 3 species of 2.2 to 16.7 Mb; 2.7 GB to download. Hi-C libraries: none.

**Bdap**: *Binucleata daphniae* (Microsporidia; group A). Isolate BE-OM-3, SAMN45893040. Genome 9.6 Mb (median of assemblies); genetic code 1.

- Nanopore, 0.72 Gb (75x, mean read 1.6 kb), chemistry `r9`, median read Q6.5:
  SRR31799994 (MinION, 2025; same BioSample) in PRJNA1199946: [337]; also cited by [338]
- WGS:
  SRR31799993 (Illumina NovaSeq 6000, 214.6M pairs in all; same BioSample) in PRJNA1199946: [337]; also cited by [338]
- Compare with GCA_052576015.1 (Contig, strain=BE-OM-3; the reads' own BioSample).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Microsporidia*).
- Note: an intracellular parasite: its reads likely hold its host's DNA.

**Eint**: *Encephalitozoon intestinalis* (Microsporidia; group A). Isolate ATCC 50506, SAMN13527340. Genome 2.2 Mb, 11 chromosomes; genetic code 1.

- Nanopore, 4.43 Gb (1998x, mean read 4.2 kb), chemistry `r9`, median read Q11.4:
  SRR17865590 (MinION, 2023; same BioSample) in PRJNA594722: [335], [337]; also cited by [338]
- WGS:
  SRR17865591 (Illumina MiniSeq, 11.2M pairs in all; same BioSample) in PRJNA594722: [335], [337]; also cited by [338]
- Compare with GCA_024399295.1 (Complete Genome, strain=ATCC 50506; the reads' own BioSample).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Encephalitozoon*).
- Note: an intracellular parasite: its reads likely hold its host's DNA.

**Gple**: *Glugea plecoglossi* (Microsporidia; group A). Isolate Gpl-01, SAMN63022018. Genome 16.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 2.97 Gb (177x, mean read 2.5 kb), chemistry `r9`, median read Q12.0:
  SRR40697714 (GridION, 2026; same BioSample) in PRJNA1523027: [339]
- WGS:
  SRR40697715 (Illumina NovaSeq 6000, 4.5M pairs in all; same BioSample) in PRJNA1523027: [339]
- Compare with GCA_061353175.1 (Contig, na; the reads' own BioSample).
- BUSCO `microsporidia_odb12`; BRAKER3 with AUGUSTUS's `encephalitozoon_cuniculi_GB` (shares *Microsporidia*).
- Note: an intracellular parasite: its reads likely hold its host's DNA.

### host-w-04 (reads likely holding a host's DNA)

WGS; 1 species of 1127.7 to 1127.7 Mb; 40.3 GB to download. Hi-C libraries: none.

**Mcic**: *Massospora cicadina* (Entomophthoromycetes; group A). Isolate MCPNR19, SAMN24722893. Genome 1127.7 Mb (median of assemblies); genetic code 1.

- Nanopore, 29.73 Gb (26x, mean read 2.5 kb), chemistry `r9`, median read Q12.2:
  SRR17553520, SRR17553521, SRR17553522, SRR17553523, SRR17553524 (MinION, 2022; same BioSample) in PRJNA795459: [340], [341]
- WGS:
  SRR17553525, SRR17553526 (Illumina NovaSeq 6000, 86.8M pairs in all; same BioSample) in PRJNA795459: [340], [341]
- Compare with GCA_022478985.1 (Contig, strain=MCPNR19; the reads' own BioSample).
- BUSCO `fungi_odb12`; BRAKER3 with AUGUSTUS's `conidiobolus_coronatus` (shares *Entomophthorales*).
- Note: an insect pathogen: its reads may hold its host's DNA.


## Left out

Species of the list not in a pool, and runs set aside after their reads were
checked (their names, qualities, ligation junctions or pairs' distances).

| What | ID or run | Species | Why |
|---|---|---|---|
| species | AlteSpx | Alternaria sp. | assembled already, under another name: so not in group B; nor in A, its Hi-C and WGS not of its BioSample |
| species | BarnSpx | Barnettozyma sp. | assembled already, under another name: so not in group B; nor in A, its Hi-C and WGS not of its BioSample |
| species | CandSporthopsi | Candida sp. 'orthopsilosis hybrid AA6_1' | an interspecific hybrid or fusant |
| species | Crneo | Cryptococcus neoformans x Cryptococcus deneoformans | an interspecific hybrid or fusant |
| species | FungSpR64 | fungal sp. R64 | a synthetic Saccharomyces cerevisiae strain (SCRaMbLE) labelled fungal sp. |
| species | Haopu | Hanseniaspora opuntiae x Hanseniaspora pseudoguilliermondii | an interspecific hybrid or fusant |
| species | Ogpol | Ogataea polymorpha x Ogataea parapolymorpha | an interspecific hybrid or fusant |
| species | Saccere | Saccharomyces cerevisiae x Saccharomyces paradoxus | an interspecific hybrid or fusant |
| species | Sacer | Saccharomyces cerevisiae/Schizosaccharomyces pombe fusant | an interspecific hybrid or fusant |
| species | Scer | Saccharomyces cerevisiae | in the yeast pool already run (docs/real-runs.md) |
| species | Spas | Saccharomyces pastorianus | an interspecific hybrid or fusant |
| species | Spom | Schizosaccharomyces pombe | in the yeast pool already run (docs/real-runs.md) |
| run (ont) | SRR19486031 | Epichloe typhina | PacBio CLR reads (read names m64141e_...), no qualities: labelled Oxford Nanopore in ENA |
| run (ont) | SRR38032439 | Pochonia chlamydosporia | PacBio HiFi reads (read names m84071_.../ccs): labelled Oxford Nanopore in ENA |
| run (ont) | SRR40536152 | Trichosporon asahii var. asahii | PacBio HiFi reads (read names m84129_.../ccs): labelled Oxford Nanopore in ENA |
| run (ont) | SRR22436052 | Rhizoctonia solani | no base qualities (every base Q0): chopper's quality filter would drop every read |
| run (hic) | SRR27501865 | Colletotrichum gloeosporioides | not proximity ligation: all mapped pairs within 1 kb of each other (a WGS library labelled Hi-C) |
| run (hic) | ERR11904112 | Hericium erinaceus | 5% of its pairs map to the species' reference (GCA_006506795.2): another genome than the species' |
| run (wgs) | SRR949937 | Kwoniella botswanensis | a mate-pair, jumping or linked-read library (Solexa-162816 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR18971041 | Bacidia rubella | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR17574378 | Fusarium solani | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR17066038 | Xylariaceae sp. X802 | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17066029 | Xylariaceae sp. X802 | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17066030 | Xylariaceae sp. X802 | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | ERR16916641 | Vishniacozyma victoriae | named or prepared as RNA, labelled WGS (VIVI0_RNA1 | Illumina NovaSeq X sequencing | RANDOM) |
| run (wgs) | SRR20818246 | Moniliophthora roreri | a mate-pair, jumping or linked-read library (mrorMP | Illumina HiSeq 2500 sequencing: MroreriMCA2952MatePairs | size fraction; nominal length nan) |
| run (wgs) | DRR042669 | Wickerhamiella versatilis | a mate-pair, jumping or linked-read library (Illumina HiSeq 2500 paired end sequencing: Illumina HiSeq 2500 paired end sequen; nominal length 3300) |
| run (wgs) | SRR32104455 | Verticillium albo-atrum | a Hi-C library labelled WGS (Val Hi-C | NextSeq 2000 sequencing: Verticillium albo-atrum | DNase) |
| run (wgs) | SRR17066023 | Xylariaceae sp. X187 | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17066042 | Xylariaceae sp. X187 | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR17760762 | Lachancea cidri | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464496 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464497 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR798891 | Kwoniella bestiolae CBS 10118 | a mate-pair, jumping or linked-read library (Solexa-132813 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR798686 | Kwoniella dejecticola CBS 10117 | a mate-pair, jumping or linked-read library (Solexa-132821 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (rna) | SRR17863343 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17863344 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR18312935 | Entomophthora muscae | a mate-pair, jumping or linked-read library (Chromium10X_UCB | Illumina HiSeq 4000 sequencing: 10X DNA Sequencing of Entomoph; nominal length nan) |
| run (wgs) | DRR720442 | Morchella sp. Mel-49 | named or prepared as RNA, labelled WGS (MB75SC_L3_1.fq.gz | Illumina NovaSeq X paired end sequencing: Illumina NovaSeq X) |
| run (wgs) | SRR21762768 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21762762 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21762763 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR21493546 | Trichothecium roseum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21843300 | Trichothecium roseum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR17374239 | Saccharomyces cerevisiae S288C | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460104 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460105 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097913 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097914 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR949809 | Cryptococcus depauperatus CBS 7841 | a mate-pair, jumping or linked-read library (Solexa-162783 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR15058294 | Fusarium graminearum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR15023655 | Fusarium graminearum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR15023654 | Fusarium graminearum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR15058293 | Fusarium graminearum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR949815 | Cryptococcus wingfieldii CBS 7118 | a mate-pair, jumping or linked-read library (Solexa-162801 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (rna) | SRR23237862 | Marasmius tenuissimus | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR23237863 | Marasmius tenuissimus | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR14425513 | Biscogniauxia mediterranea | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR27322279 | Morchella norvegiensis | its title names another species (Morchella eohespera) than its sample (M. norvegiensis) |
| run (wgs) | SRR8526367 | Saccharomyces x bayanus | a Tn-seq library labelled WGS |
| run (wgs) | SRR949936 | Kwoniella botswanensis | a mate-pair, jumping or linked-read library (Solexa-162816 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | ERR16916642 | Vishniacozyma victoriae | named or prepared as RNA, labelled WGS (VIVI0_RNA2 | Illumina NovaSeq X sequencing | RANDOM) |
| run (wgs) | SRR17760723 | Lachancea cidri | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464498 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464499 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR798257 | Kwoniella bestiolae CBS 10118 | a mate-pair, jumping or linked-read library (Solexa-132813 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR798273 | Kwoniella dejecticola CBS 10117 | a mate-pair, jumping or linked-read library (Solexa-132821 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (rna) | SRR17863345 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17863346 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR21762769 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21762764 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21762765 | Sclerotinia nivalis | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR18476775 | Trichothecium roseum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460106 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460107 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097915 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097916 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR949808 | Cryptococcus depauperatus CBS 7841 | a mate-pair, jumping or linked-read library (Solexa-162783 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR949817 | Cryptococcus wingfieldii CBS 7118 | a mate-pair, jumping or linked-read library (Solexa-162801 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (rna) | SRR23237864 | Marasmius tenuissimus | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | ERR16916643 | Vishniacozyma victoriae | named or prepared as RNA, labelled WGS (VIVI0_RNA3 | Illumina NovaSeq X sequencing | RANDOM) |
| run (wgs) | SRR17760759 | Lachancea cidri | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464500 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464501 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR823279 | Kwoniella bestiolae CBS 10118 | a mate-pair, jumping or linked-read library (Solexa-132813 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (wgs) | SRR823281 | Kwoniella dejecticola CBS 10117 | a mate-pair, jumping or linked-read library (Solexa-132821 | Illumina HiSeq 2000 paired end sequencing: Illumina whole genome; nominal length 5000) |
| run (rna) | SRR17863347 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR17863348 | Purpureocillium lilacinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR18490842 | Trichothecium roseum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460108 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR22460109 | Yarrowia lipolytica | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097917 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR19097918 | Penicillium citrinum | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (wgs) | SRR17760733 | Lachancea cidri | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464502 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464503 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464504 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464505 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464506 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |
| run (rna) | SRR21464507 | Colletotrichum graminicola | ENA serves no pair of FASTQ files (_1, _2) for it |

## References

1. Zeng Q, Cao W, Xing L, Qin G, Wu J, Nagle MF, et al. (2020) A novel high-accuracy genome assembly method utilizing a high-throughput workflow. bioRxiv. https://doi.org/10.1101/2020.11.26.400507 Preprint.
2. Han JN, Li Y, Li W, Yan HH, Yuan F, Chen HG, et al. (2025) Haplotype-resolved telomere-to-telomere genome assembly of the dikaryotic fungus pathogen Rhizoctonia cerealis. Sci Data 12(1):951. https://doi.org/10.1038/s41597-025-05260-w PMID 40481055.
3. Ren Y, Liu T, Zhao H, Qian Q, Cui L, Sun Z, et al. (2026) Infection mechanisms of Rhizoctonia cerealis in wheat. Imeta 5(5):e70174. https://doi.org/10.1002/imt2.70174 PMID 42840181.
4. Liang X, Cao M, Li S, Kong Y, Rollins JA, Zhang R, et al. (2020) Highly Contiguous Genome Resource of Colletotrichum fructicola Generated Using Long-Read Sequencing. Mol Plant Microbe Interact 33(6):790-793. https://doi.org/10.1094/mpmi-11-19-0316-a PMID 32163336.
5. Liang X, Yu W, Meng Y, Shang S, Tian H, Zhang Z, et al. (2024) Genome comparisons reveal accessory genes crucial for the evolution of apple Glomerella leaf spot pathogenicity in Colletotrichum fungi. Mol Plant Pathol 25(4):e13454. https://doi.org/10.1111/mpp.13454 PMID 38619507.
6. Liang X, Wei T, Cao M, Zhang X, Liu W, Kong Y, et al. (2019) The MAP Kinase CfPMK1 Is a Key Regulator of Pathogenesis, Development, and Stress Tolerance of Colletotrichum fructicola. Front Microbiol 10:1070. https://doi.org/10.3389/fmicb.2019.01070 PMID 31164876.
7. Liu W, Liang X, Gleason ML, Cao M, Zhang R, Sun G. (2020) Transcription Factor CfSte12 of Colletotrichum fructicola Is a Key Regulator of Early Apple Glomerella Leaf Spot Pathogenesis. Appl Environ Microbiol 87(1):e02212-20. https://doi.org/10.1128/aem.02212-20 PMID 33067192.
8. Liang X, Yao L, Hao X, Li B, Kong Y, Lin Y, et al. (2021) Molecular Dissection of Perithecial Mating Line Development in Colletotrichum fructicola, a Species with a Nontypical Mating System Featuring Plus-to-Minus Switch and Plus-Minus-Mediated Sexual Enhancement. Appl Environ Microbiol 87(12):e0047421. https://doi.org/10.1128/aem.00474-21 PMID 33863706.
9. Han YC, Zeng XG, Guo C, Zhang QH, Chen FY, Ren L, et al. (2022) Reproduction response of Colletotrichum fungi under the fungicide stress reveals new aspects of chemical control of fungal diseases. Microb Biotechnol 15(2):431-441. https://doi.org/10.1111/1751-7915.13754 PMID 33470538.
10. Liu W, Zhang W, Shi W, Pan Y, Dai P, Yang C, et al. (2026) Colletotrichum fructicola CfGti1 Transcriptionally Regulates Penetration, Colonization, and Pathogenicity on Apple. J Fungi (Basel) 12(1):36. https://doi.org/10.3390/jof12010036 PMID 41590448.
11. Li N, Geiser DM, Steenwyk JL, Tsuchida C, Koike S, Slinski S, et al. (2025) A Systematic Approach for Identifying Unique Genomic Sequences for Fusarium oxysporum f. sp. lactucae Race 1 and Development of Molecular Diagnostic Tools. Phytopathology 115(2):204-217. https://doi.org/10.1094/phyto-04-24-0142-r PMID 39446906.
12. Li N, Steenwyk JL, O'Donnell S, Gluck-Thaler E, Kane SM, Geiser DM, et al. (2026) Assembling telomere-to-telomere genomes of Fusarium oxysporum f. sp. lactucae provides a roadmap for studying genome and phenotype evolution. BMC Genomics 27(1):406. https://doi.org/10.1186/s12864-026-12744-5 PMID 41947037.
13. Liu W, Shi X, Cai Y, Sun W, He P, Perez-Moreno J, et al. (2024) Two near-chromosomal-level genomes of globally-distributed Macroascomycete based on single-molecule fluorescence and Hi-C methods. Sci Data 11(1):964. https://doi.org/10.1038/s41597-024-03794-z PMID 39231989.
14. Jones A, Stanley D, Ferguson S, Schwessinger B, Borevitz J, Warthmann N. (2023) Cost-conscious generation of multiplexed short-read DNA libraries for whole-genome sequencing. PLoS One 18(1):e0280004. https://doi.org/10.1371/journal.pone.0280004 PMID 36706059.
15. Wang Y, Yin M, Luo Q, He F. (2026) Two divergent haploid nuclei shaped the landscape of population diversity in wheat stripe rust Puccinia striiformis f. sp. tritici. Commun Biol 9(1):1274. https://doi.org/10.1038/s42003-026-10468-6 PMID 42298063.
16. Coelho MA, David-Palma M, Shea T, Bowers K, McGinley-Smith S, Mohammad AW, et al. (2024) Comparative genomics of the closely related fungal genera Cryptococcus and Kwoniella reveals karyotype dynamics and suggests evolutionary mechanisms of pathogenesis. PLoS Biol 22(6):e3002682. https://doi.org/10.1371/journal.pbio.3002682 PMID 38843310.
17. Hong L, Fan Q, Tao N, Wang P, Liu P, Leng J, et al. (2026) Chromosome-Level Genome Assembly of Morchella sextelata Reveals Its Early Divergence and Adaptive Evolution. J Fungi (Basel) 12(5):352. https://doi.org/10.3390/jof12050352 PMID 42187834.
18. Jiang N, Li Z, Dai Y, Liu Z, Han X, Li Y, et al. (2025) Massive genome investigations reveal insights of prevalent introgression for environmental adaptation and triterpene biosynthesis in Ganoderma. Mol Ecol Resour 25(5):e13718. https://doi.org/10.1111/1755-0998.13718 PMID 36214617.
19. Cho SE, Kwag YN, Lee DH, Kim CS. (2022) Chromosome-Level Genome Assembly of Trichoderma cornu-damae Using Hi-C Data. Microbiol Resour Announc 11(11):e0014222. https://doi.org/10.1128/mra.00142-22 PMID 36197288.
20. Lee HY, Jo JW, Kwak YN, Lee H, Ryu H, Sung J, et al. (2022) The complete mitochondrial genome of the poisonous mushroom Trichoderma cornu-damae (Hypocreaceae). Mitochondrial DNA B Resour 7(11):1899-1901. https://doi.org/10.1080/23802359.2022.2135393 PMID 36353061.
21. Coelho MA, David-Palma M, Shea T, Bowers K, McGinley-Smith S, Mohammad AW, et al. (2024) Comparative genomics of Cryptococcus and Kwoniella reveals pathogenesis evolution and contrasting karyotype dynamics via intercentromeric recombination or chromosome fusion. bioRxiv:2023.12.27.573464. https://doi.org/10.1101/2023.12.27.573464 PMID 38234769. Preprint.
22. Helmstetter N, Harrison K, Gregory J, Harrison J, Ballou E, Farrer RA. (2025) A near-complete telomere-to-telomere genome assembly for Batrachochytrium dendrobatidis GPL JEL423 reveals a larger CBM18 gene family and a smaller M36 metalloprotease gene family than previously recognized. G3 (Bethesda) 15(2):jkae304. https://doi.org/10.1093/g3journal/jkae304 PMID 39709617.
23. Helmstetter N, Harrison K, Greggory J, Harrison J, Ballou E, Farrer RA. (2024) A near-complete telomere-to-telomere genome assembly for  Batrachochytrium dendrobatidis  GPL JEL423 reveals a CBM18 gene family expansion and a M36 metalloprotease gene family contraction. bioRxiv. https://doi.org/10.1101/2024.10.22.619730 Preprint.
24. Farrer RA, Martel A, Verbrugghe E, Abouelleil A, Ducatelle R, Longcore JE, et al. (2017) Genomic innovations linked to infection strategies across emerging pathogenic chytrid fungi. Nat Commun 8:14742. https://doi.org/10.1038/ncomms14742 PMID 28322291.
25. Wacker T, Helmstetter N, Wilson D, Fisher MC, Studholme DJ, Farrer RA. (2023) Two-speed genome evolution drives pathogenicity in fungal pathogens of animals. Proc Natl Acad Sci U S A 120(2):e2212633120. https://doi.org/10.1073/pnas.2212633120 PMID 36595674.
26. Haase MAB, Lazar-Stefanita L, Baudry L, Wudzinska A, Zhou X, Rokas A, et al. (2026) Ancient co-option of LTR retrotransposons as yeast centromeres. Nature 651(8107):1004-1011. https://doi.org/10.1038/s41586-025-10092-0 PMID 41708848.
27. Yan Z, Shi X, Cai Y, Sun W, He P, Wu L, et al. (2025) Chromosome-level genome assemblies of Verpa bohemica and Verpa conica. Sci Data 12(1):880. https://doi.org/10.1038/s41597-025-05224-0 PMID 40425600.
28. Yang C, Ma L, Xiao D, Liu X, Jiang X, Ying Z, et al. (2021) Chromosome-scale assembly of the Sparassis latifolia genome obtained using long-read and Hi-C sequencing. G3 (Bethesda) 11(8):jkab173. https://doi.org/10.1093/g3journal/jkab173 PMID 34021320.
29. Yang C, Ma L, Xiao D, Liu X, Jiang X, Lin Y. (2022) Comparative transcriptomics reveals unique pine wood decay strategies in the Sparassis latifolia. Sci Rep 12(1):19875. https://doi.org/10.1038/s41598-022-24171-z PMID 36400936.
30. Hession C, Byrne KP, Wolfe KH, Butler G. (2025) Centromeres in budding yeasts are conserved in chromosomal location but not in structure. PLoS Genet 21(12):e1011814. https://doi.org/10.1371/journal.pgen.1011814 PMID 41359681.
31. Roach MJ, Borneman AR. (2020) New genome assemblies reveal patterns of domestication and adaptation across Brettanomyces (Dekkera) species. BMC Genomics 21(1):194. https://doi.org/10.1186/s12864-020-6595-z PMID 32122298.
32. Nejati F, Junne S, Kurreck J, Neubauer P. (2020) Quantification of Major Bacteria and Yeast Species in Kefir Consortia by Multiplex TaqMan qPCR. Front Microbiol 11:1291. https://doi.org/10.3389/fmicb.2020.01291 PMID 32625186.
33. Wasmuth I, Ibrahim A, Köhler P, Hovhannisyan H, Marcet-Houben M, Gabaldón T, et al. (2026) Growth promotion of milk-associated Candida zeylanoides by a cyclic lipopeptide produced by Pseudomonas. ISME J 20(1):wrag033. https://doi.org/10.1093/ismejo/wrag033 PMID 41714189.
34. Schusterbauer V, Fischer JE, Gangl S, Schenzle L, Rinnofner C, Geier M, et al. (2022) Whole Genome Sequencing Analysis of Effects of CRISPR/Cas9 in Komagataella phaffii: A Budding Yeast in Distress. J Fungi (Basel) 8(10):992. https://doi.org/10.3390/jof8100992 PMID 36294556.
35. Mure A, Sugiura Y, Maeda R, Honda K, Sakurai N, Takahashi Y, et al. (2023) Identification of key yeast species and microbe-microbe interactions impacting larval growth of Drosophila in the wild. Elife 12:RP90148. https://doi.org/10.7554/elife.90148 PMID 38150375.
36. Demers EG, Biermann AR, Masonjones S, Crocker AW, Ashare A, Stajich JE, et al. (2018) Evolution of drug resistance in an antifungal-naive chronic Candida lusitaniae infection. Proc Natl Acad Sci U S A 115(47):12040-12045. https://doi.org/10.1073/pnas.1807698115 PMID 30389707.
37. Demers EG, Stajich JE, Ashare A, Occhipinti P, Hogan DA. (2021) Balancing Positive and Negative Selection: In Vivo Evolution of Candida lusitaniae MRR1. mBio 12(2):e03328-20. https://doi.org/10.1128/mbio.03328-20 PMID 33785623.
38. Sanglard D. (2019) Finding the needle in a haystack: Mapping antifungal drug resistance in fungal pathogen by genomic approaches. PLoS Pathog 15(1):e1007478. https://doi.org/10.1371/journal.ppat.1007478 PMID 30703166.
39. Mutalová S, Hodorová V, Brázdovič F, Cillingová A, Tomáška Ľ, Brejová B, et al. (2024) Chromosome-level genome assembly of an auxotrophic strain of the pathogenic yeast Candida parapsilosis. Microbiol Resour Announc 13(9):e0034724. https://doi.org/10.1128/mra.00347-24 PMID 39083682.
40. Bigey F, Menatong Tene X, Wessner M, Devillers H, Pradal M, Cruaud C, et al. (2025) Insights into the genomic and phenotypic diversity of Monosporozyma unispora strains isolated from anthropic environments. FEMS Yeast Res 25:foaf016. https://doi.org/10.1093/femsyr/foaf016 PMID 40121180.
41. Crandall JG, Fisher KJ, Sato TK, Hittinger CT. (2023) Ploidy evolution in a wild yeast is linked to an interaction between cell type and metabolism. PLoS Biol 21(11):e3001909. https://doi.org/10.1371/journal.pbio.3001909 PMID 37943740.
42. Shaw M, Vega-Estevez S, Price RJ, Davis J, Uyl C, Buscaino A. (2026) Engineering genome instability at repetitive elements reveals distinct roles for balanced rearrangements and ploidy in adaptation of a human fungal pathogen. Genome Res:gr.281873.126. https://doi.org/10.1101/gr.281873.126 PMID 43078607.
43. Lockhart SR, Etienne KA, Vallabhaneni S, Farooqi J, Chowdhary A, Govender NP, et al. (2017) Simultaneous Emergence of Multidrug-Resistant Candida auris on 3 Continents Confirmed by Whole-Genome Sequencing and Epidemiological Analyses. Clin Infect Dis 64(2):134-140. https://doi.org/10.1093/cid/ciw691 PMID 27988485.
44. Muñoz JF, Gade L, Chow NA, Loparev VN, Juieng P, Berkow EL, et al. (2018) Genomic insights into multidrug-resistance, mating and virulence in Candida auris and related emerging species. Nat Commun 9(1):5346. https://doi.org/10.1038/s41467-018-07779-6 PMID 30559369.
45. Sekizuka T, Iguchi S, Umeyama T, Inamine Y, Makimura K, Kuroda M, et al. (2019) Clade II Candida auris possess genomic structural variations related to an ancestral strain. PLoS One 14(10):e0223433. https://doi.org/10.1371/journal.pone.0223433 PMID 31596885.
46. Misas E, Chow NA, Gómez OM, Muñoz JF, McEwen JG, Litvintseva AP, et al. (2020) Mitochondrial Genome Sequences of the Emerging Fungal Pathogen Candida auris. Front Microbiol 11:560332. https://doi.org/10.3389/fmicb.2020.560332 PMID 33193142.
47. Narayanan A, Kumar P, Chauhan A, Kumar M, Yadav K, Banerjee A, et al. (2022) Directed Evolution Detects Supernumerary Centric Chromosomes Conferring Resistance to Azoles in Candida auris. mBio 13(6):e0305222. https://doi.org/10.1128/mbio.03052-22 PMID 36445083.
48. Brysch-Herzberg M, Jia GS, Sipiczki M, Seidel M, Zhang WC, Du LL. (2024) Reinstatement of the fission yeast species Schizosaccharomyces versatilis Wickerham et Duprat, a sibling species of Schizosaccharomyces japonicus. Yeast 41(3):108-127. https://doi.org/10.1002/yea.3922 PMID 38450805.
49. Bouwknegt J, Wiersma SJ, Ortiz-Merino RA, Doornenbal ESR, Buitenhuis P, Giera M, et al. (2021) A squalene-hopene cyclase in Schizosaccharomyces japonicus represents a eukaryotic adaptation to sterol-limited anaerobic environments. Proc Natl Acad Sci U S A 118(32):e2105225118. https://doi.org/10.1073/pnas.2105225118 PMID 34353908.
50. Giordano F, Aigrain L, Quail MA, Coupland P, Bonfield JK, Davies RM, et al. (2017) De novo yeast genome assemblies from MinION, PacBio and MiSeq platforms. Sci Rep 7(1):3935. https://doi.org/10.1038/s41598-017-03996-z PMID 28638050.
51. Gatter T, von Löhneysen S, Fallmann J, Drozdova P, Hartmann T, Stadler PF. (2021) LazyB: fast and cheap genome assembly. Algorithms Mol Biol 16(1):8. https://doi.org/10.1186/s13015-021-00186-5 PMID 34074310.
52. Tay AP, Didi K, Wickramarachchi A, Bauer DC, Wilson LOW, Maselko M. (2024) Synsor: a tool for alignment-free detection of engineered DNA sequences. Front Bioeng Biotechnol 12:1375626. https://doi.org/10.3389/fbioe.2024.1375626 PMID 39070163.
53. Macdonald E, Whibley A, Waters PD, Patel H, Edwards RJ, Ganley ARD. (2024) Origin and maintenance of large ribosomal RNA gene repeat size in mammals. Genetics 228(1):iyae121. https://doi.org/10.1093/genetics/iyae121 PMID 39044674.
54. Kaya A, Phua CZJ, Lee M, Wang L, Tyshkovskiy A, Ma S, et al. (2021) Evolution of natural lifespan variation and molecular strategies of extended lifespan in yeast. Elife 10:e64860. https://doi.org/10.7554/elife.64860 PMID 34751131.
55. Brejová B, Hodorová V, Mutalová S, Cillingová A, Tomáška Ľ, Vinař T, et al. (2024) Chromosome-level genome assembly of the yeast Lodderomyces beijingensis reveals the genetic nature of metabolic adaptations and identifies subtelomeres as hotspots for amplification of mating type loci. DNA Res 31(3):dsae014. https://doi.org/10.1093/dnares/dsae014 PMID 38686638.
56. Boonekamp FJ, Dashko S, van den Broek M, Gehrmann T, Daran JM, Daran-Lapujade P. (2018) The Genetic Makeup and Expression of the Glycolytic and Fermentative Pathways Are Highly Conserved Within the Saccharomyces Genus. Front Genet 9:504. https://doi.org/10.3389/fgene.2018.00504 PMID 30505317.
57. Macías LG, Morard M, Toft C, Barrio E. (2019) Comparative Genomics Between Saccharomyces kudriavzevii and S. cerevisiae Applied to Identify Mechanisms Involved in Adaptation. Front Genet 10:187. https://doi.org/10.3389/fgene.2019.00187 PMID 30930934.
58. Petruzziello E, Blaiotta G, Pittari E, Piombino P, Aponte M. (2023) Isolation and Characterization of Cryotolerant Yeasts from Fiano di Avellino Grapes Fermented at Low Temperatures. Foods 12(3):526. https://doi.org/10.3390/foods12030526 PMID 36766056.
59. Vega-Estévez S, Armitage A, Bates HJ, Harrison RJ, Buscaino A. (2021) The Genome of the CTG(Ser1) Yeast Scheffersomyces stipitis Is Plastic. mBio 12(5):e0187121. https://doi.org/10.1128/mbio.01871-21 PMID 34488452.
60. Vega-Estévez S, Armitage A, Dien BS, Slininger PJ, Buscaino A. (2026) Structural genome variation drives adaptation of the xylose-fermenting yeast Scheffersomyces stipitis to lignocellulosic hydrolysates. Chromosome Res 34(1):21. https://doi.org/10.1007/s10577-026-09813-6 PMID 42684468.
61. Kobayashi Y, Kayamori A, Aoki K, Shiwa Y, Matsutani M, Fujita N, et al. (2023) Chromosome-level genome assemblies of Cutaneotrichosporon spp. (Trichosporonales, Basidiomycota) reveal imbalanced evolution between nucleotide sequences and chromosome synteny. BMC Genomics 24(1):609. https://doi.org/10.1186/s12864-023-09718-2 PMID 37821828.
62. Lang BF, Jakubkova M, Hegedusova E, Daoud R, Forget L, Brejova B, et al. (2014) Massive programmed translational jumping in mitochondria. Proc Natl Acad Sci U S A 111(16):5926-5931. https://doi.org/10.1073/pnas.1322190111 PMID 24711422.
63. Brejová B, Lichancová H, Brázdovič F, Hegedűsová E, Forgáčová Jakúbková M, Hodorová V, et al. (2019) Genome sequence of the opportunistic human pathogen Magnusiomyces capitatus. Curr Genet 65(2):539-560. https://doi.org/10.1007/s00294-018-0904-y PMID 30456648.
64. Yoshihashi Y, Degawa Y. (2023) Novel Metschnikowia yeasts from the gut of green lacewing in Japan. Antonie Van Leeuwenhoek 116(12):1295-1304. https://doi.org/10.1007/s10482-023-01887-0 PMID 37755530.
65. Brejová B, Hodorová V, Lichancová H, Gafurov A, Bujna D, Brázdovič F, et al. (2026) Noncanonical chromosomal-end-specific telomeric repeat arrays in naturally telomerase-negative yeasts. Nucleic Acids Res 54(10):gkag566. https://doi.org/10.1093/nar/gkag566 PMID 42240619.
66. Brejová B, Lichancová H, Hodorová V, Neboháčová M, Tomáška Ľ, Vinař T, et al. (2019) Genome Sequence of an Arthroconidial Yeast, Saprochaete fungicola CBS 625.85. Microbiol Resour Announc 8(15):e00092-19. https://doi.org/10.1128/mra.00092-19 PMID 30975801.
67. He M, Zhang K, Hong QX, Fang YC, Xiong YR, Wang YK, et al. (2026) Accelerating yeast adaptation: harnessing thermal stress for genomic diversification and thermotolerance in Yarrowia lipolytica. Bioresour Technol 458:135071. https://doi.org/10.1016/j.biortech.2026.135071 PMID 42250819.
68. Lichancová H, Hodorová V, Sienkiewicz K, Penir SMU, Afanasyev P, Boceck D, et al. (2019) Genome Sequence of Flavor-Producing Yeast Saprochaete suaveolens NRRL Y-17571. Microbiol Resour Announc 8(9):e00094-19. https://doi.org/10.1128/mra.00094-19 PMID 30834381.
69. Pavale S, Eijsink VGH, La Rosa SL. (2025) Improved genome assembly of Onygena corvina, a keratin-degrading fungus. BMC Res Notes 18(1):503. https://doi.org/10.1186/s13104-025-07566-9 PMID 41345888.
70. Li C, Xie Z, Zhao D, Li B, Wang D, Chang L, Feng F, Zheng L, Wang X, Shao M, Miao S, Sun Y, Cheng P, Yu G. (2024). Multi-omics analysis provides insights into the enhancement of β-carotene and torularhodin production in oleaginous red yeast Sporobolomyces pararoseus under H2O2-induced oxidative stress. LWT 197:115947. https://doi.org/10.1016/j.lwt.2024.115947
71. Zhao D, Zeng N, Wang D, Li B, Yu G, Li C. (2025) Exploring the Influence Mechanism of Low/High Temperatures on Carotenoid Production in Sporobolomyces pararoseus: Insights From Physiological and Transcriptomic Analyses. Biotechnol Bioeng 122(7):1615-1626. https://doi.org/10.1002/bit.28985 PMID 40170396.
72. Kadooka C, Nakamura E, Kubo S, Okutsu K, Yoshizaki Y, Takamine K, et al. (2020) Analysis of the fungal population involved in Katsuobushi production. J Gen Appl Microbiol 66(4):239-243. https://doi.org/10.2323/jgam.2019.09.003 PMID 32009019.
73. Wang Z, Jin Q, Li Q, Ou X, Li S, Liu Z, et al. (2022) Multiplex PCR Identification of Aspergillus cristatus and Aspergillus chevalieri in Liupao Tea Based on Orphan Genes. Foods 11(15):2217. https://doi.org/10.3390/foods11152217 PMID 35892804.
74. Fortuna K, Kajin M, Gostinčar C. (2026) Stress-Induced Cross-Protection and Combined Stress Responses in Extremotolerant Black Yeasts. J Fungi (Basel) 12(1):43. https://doi.org/10.3390/jof12010043 PMID 41590455.
75. Zaccaron AZ, Lassagne A, Søndreli KL, Sudermann MA, Alcalá Briseño RI, Grünwald NJ, et al. (2026) The poplar pathogen Sphaerulina musiva has a dynamic genome architecture marked by chromosomal inversions and changes in transposable element abundance. Microb Genom 12(1). https://doi.org/10.1099/mgen.0.001603 PMID 41498781.
76. Li C, Cheng P, Sun Y, Qin D, Yu G. (2021) High-Quality Genome Assembly of Oleaginous Red Yeast Sporobolomyces roseus CGMCC 2.4355. Genome Biol Evol 13(12):evab258. https://doi.org/10.1093/gbe/evab258 PMID 34864973.
77. Yang H, Wang Y. (2025) From fragmentation to resolution: high-fidelity genome assembly of zancudomyces culisetae through comparative insights from PacBio, Nanopore, and Illumina sequencing. G3 (Bethesda) 15(11):jkaf204. https://doi.org/10.1093/g3journal/jkaf204 PMID 40888030.
78. Rinker DC, Sauters TJC, Steffen K, Gumilang A, Raja HA, Rangel-Grimaldo M, et al. (2024) Strain heterogeneity in a non-pathogenic Aspergillus fungus highlights factors associated with virulence. Commun Biol 7(1):1082. https://doi.org/10.1038/s42003-024-06756-8 PMID 39232082.
79. Wagner L, Stielow JB, de Hoog GS, Bensch K, Schwartze VU, Voigt K, et al. (2020) A new species concept for the clinically relevant Mucor circinelloides complex. Persoonia 44:67-97. https://doi.org/10.3767/persoonia.2020.44.03 PMID 33116336.
80. Pérez-Arques C, Navarro-Mendoza MI, Xu Z, Walther G, Heitman J. (2025) RNAi epimutations conferring antifungal drug resistance are inheritable. Nat Commun 16(1):7293. https://doi.org/10.1038/s41467-025-62572-6 PMID 40775213.
81. Son YE, Pérez-Arques C, Heitman J. (2026) Epimutations driven by RNAi or heterochromatin evoke transient antimicrobial drug resistance in pathogenic Mucor fungi. PLoS Biol 24(2):e3003598. https://doi.org/10.1371/journal.pbio.3003598 PMID 41628159.
82. Mohammadi S, Gauthier J, Nguyen GQH, Vincent AT, Bahramnejad B, Levesque RC. (2025) Complete Genome Sequence of Pithoascus kurdistanensis CBS 149789, an Endophytic Fungus Isolated from Papaver bracteatum. J Fungi (Basel) 11(12):861. https://doi.org/10.3390/jof11120861 PMID 41440687.
83. Voorhies M, Cohen S, Shea TP, Petrus S, Muñoz JF, Poplawski S, et al. (2022) Chromosome-Level Genome Assembly of a Human Fungal Pathogen Reveals Synteny among Geographically Distinct Species. mBio 13(1):e0257421. https://doi.org/10.1128/mbio.02574-21 PMID 35089059.
84. Heater S, Voorhies M, Sil A. (2026) Genome dynamics and chromosome structural variations in Histoplasma ohiense, a fungal pathogen of humans. G3 (Bethesda) 16(7):jkag118. https://doi.org/10.1093/g3journal/jkag118 PMID 42080511.
85. Gilmore SA, Voorhies M, Gebhart D, Sil A. (2015) Genome-Wide Reprogramming of Transcript Architecture by Temperature Specifies the Developmental States of the Human Pathogen Histoplasma. PLoS Genet 11(7):e1005395. https://doi.org/10.1371/journal.pgen.1005395 PMID 26177267.
86. Lin Y, Liu W, Liu Y, Lee H, Lin Y, Chang E, et al. (2021) Genomes of keystone  Mortierella  species lead to better  in silico  prediction of soil mycobiome functions from Taiwan’s offshore islands. bioRxiv. https://doi.org/10.1101/2021.12.20.473467 Preprint.
87. Krabberød AK, Stokke E, Thoen E, Skrede I, Kauserud H. (2025) The Ribosomal Operon Database: A Full-Length rDNA Operon Database Derived From Genome Assemblies. Mol Ecol Resour 25(1):e14031. https://doi.org/10.1111/1755-0998.14031 PMID 39428982.
88. Futagami T, Mori K, Kadooka C, Niihara H, Tashiro K, Tamaki H, et al. (2021) Chromosome-Level Genome Sequence of Aspergillus puulaauensis MK2, a Fungus Isolated from a Dead Hard Tick. Microbiol Resour Announc 10(36):e0037221. https://doi.org/10.1128/mra.00372-21 PMID 34498921.
89. Liu M, Yang W, Gu X, Xiao Y, Yang L, Zhang Z, et al. (2024) A Nanopore-sequenced high-quality genome of the Bipolaris oryzae strain Bo-1. Microbiol Resour Announc 13(11):e0038824. https://doi.org/10.1128/mra.00388-24 PMID 39365042.
90. Darino M, Urban M, Kaur N, Machado Wood A, Grimwade-Mann M, Smith D, et al. (2024) Identification and functional characterisation of a locus for target site integration in Fusarium graminearum. Fungal Biol Biotechnol 11(1):2. https://doi.org/10.1186/s40694-024-00171-8 PMID 38409036.
91. Xia A, Xu D, Zhao C, Huang Y, Yang M, Zhao Y, et al. (2026) G-protein-coupled receptor sensing of farnesol controls fungal dormancy and is susceptible to bacterial interference. Nat Microbiol 11(12):3335-3348. https://doi.org/10.1038/s41564-026-02509-x PMID 42897200.
92. Doellman MM, Sun Y, Barcenas-Peña A, Lumbsch HT, Grewe F. (2024) Rethinking asexuality: the enigmatic case of functional sexual genes in Lepraria (Stereocaulaceae). BMC Genomics 25(1):1003. https://doi.org/10.1186/s12864-024-10898-8 PMID 39455957.
93. Drott MT, Satterlee TR, Skerker JM, Pfannenstiel BT, Glass NL, Keller NP, et al. (2020) The Frequency of Sex: Population Genomics Reveals Differences in Recombination and Population Structure of the Aflatoxin-Producing Fungus Aspergillus flavus. mBio 11(4):e00963-20. https://doi.org/10.1128/mbio.00963-20 PMID 32665272.
94. Skerker JM, Pianalto KM, Mondo SJ, Yang K, Arkin AP, Keller NP, et al. (2021) Chromosome assembled and annotated genome sequence of Aspergillus flavus NRRL 3357. G3 (Bethesda) 11(8):jkab213. https://doi.org/10.1093/g3journal/jkab213 PMID 34849826.
95. Castano-Duque L, Lebar MD, Mack BM, Lohmar JM, Carter-Wientjes C. (2024) Investigating the Impact of Flavonoids on Aspergillus flavus: Insights into Cell Wall Damage and Biofilms. J Fungi (Basel) 10(9):665. https://doi.org/10.3390/jof10090665 PMID 39330424.
96. Xie Y, Zhong Y, Chang J, Kwan HS. (2021) Chromosome-level de novo assembly of Coprinopsis cinerea A43mut B43mut pab1-1 #326 and genetic variant identification of mutants using Nanopore MinION sequencing. Fungal Genet Biol 146:103485. https://doi.org/10.1016/j.fgb.2020.103485 PMID 33253902.
97. Xie Y, Chan PL, Kwan HS, Chang J. (2023) The Genome-Wide Characterization of Alternative Splicing and RNA Editing in the Development of Coprinopsis cinerea. J Fungi (Basel) 9(9):915. https://doi.org/10.3390/jof9090915 PMID 37755023.
98. Connell J, Bates HJ, Geoghegan I, Wilson F, Harrison RJ, Price RJ. (2025) Mutation of the LRG1 Rho-GAP gene is responsible for the hyper branching C-variant phenotype in the quorn mycoprotein fungus Fusarium venenatum A3/5. Fungal Biol Biotechnol 12(1):3. https://doi.org/10.1186/s40694-025-00195-8 PMID 40128830.
99. Connell J, Bates HJ, Geoghegan I, Wilson F, Harrison RJ, Price RJ. (2024) Mutation of the LRG1 Rho-GAP gene is responsible for the hyper branching C-variant phenotype in the Quorn mycoprotein fungus Fusarium venenatum A3/5. Research Square. https://doi.org/10.21203/rs.3.rs-5661805/v1 Preprint.
100. Lei R, Duan W, Wang X, Wu P. (2023) Nanopore/Illumina Hybrid Whole-Genome Sequence Resource of Plenodomus lindquistii Strain US01 Infecting Sunflower. Plant Dis 107(6):1929-1933. https://doi.org/10.1094/pdis-09-22-2055-a PMID 36510424.
101. Amaral Carneiro G, Baric S, Tomada S, Fiorenzani C, Baroncelli R, Bühlmann A. (2025) Genome resource of Phlyctema vagabunda strain 19EL15, a pathogen of post-harvest bull's eye rot of apple. Microbiol Resour Announc 14(11):e0122024. https://doi.org/10.1128/mra.01220-24 PMID 40985661.
102. Schandl A, Charest J, Mach-Aigner AR, Steiger MG. (2026) Improved genome assembly of Aspergillus niger ATCC 1015, a citric acid-producing isolate. Microbiol Resour Announc 15(7):e0028126. https://doi.org/10.1128/mra.00281-26 PMID 42214352.
103. Morris T, Gerstl F, Jung S, Cairns TC, Meyer V. (2025) The multipurpose cell factory Aspergillus niger can be engineered to produce hydroxylated collagen. Biotechnol Biofuels Bioprod 18(1):88. https://doi.org/10.1186/s13068-025-02681-y PMID 40781722.
104. Searight J, Famoso AN, Zhou XG, Doyle VP, Richards JK. (2023) A High-Quality Genome Assembly for Cercospora janseana, Causal Agent of Narrow Brown Leaf Spot of Rice. Mol Plant Microbe Interact 36(10):666-669. https://doi.org/10.1094/mpmi-10-22-0222-a PMID 37129280.
105. Chung D, Kwon YM, Yang Y. (2021) Telomere-to-telomere genome assembly of asparaginase-producing Trichoderma simmonsii. BMC Genomics 22(1):830. https://doi.org/10.1186/s12864-021-08162-4 PMID 34789157.
106. Chung D, Kwon YM, Yang Y. (2022) The complete mitochondrial genome of Trichoderma simmonsii (Hypocreales: Hypocreaceae) from the Southern Coast of Korea. Mitochondrial DNA B Resour 7(4):640-641. https://doi.org/10.1080/23802359.2022.2060766 PMID 35425856.
107. Loos A, Doykova E, Qian J, Kümmel F, Ibrahim H, Kiss L, et al. (2025) Saprotrophic Arachnopeziza Species as New Resources to Study the Obligate Biotrophic Lifestyle of Powdery Mildew Fungi. Mol Ecol Resour 25(8):e70045. https://doi.org/10.1111/1755-0998.70045 PMID 41044902.
108. Herlambang A, Guo Y, Takashima Y, Narisawa K, Ohta H, Nishizawa T. (2022) Whole-Genome Sequence of Entomortierella parvispora E1425, a Mucoromycotan Fungus Associated with Burkholderiaceae-Related Endosymbiotic Bacteria. Microbiol Resour Announc 11(1):e0110121. https://doi.org/10.1128/mra.01101-21 PMID 35023780.
109. Navarro M, Dumetz F, Groppi E, Vansteelandt M, Gadea A, Haddad M, et al. (2026) Strain-level diversity shapes competitive outcomes in  Fusarium  : a multi-omic synthesis of fungal warfare. bioRxiv. https://doi.org/10.64898/2026.08.17.744998 Preprint.
110. Lysøe E, Harris LJ, Walkowiak S, Subramaniam R, Divon HH, Riiser ES, et al. (2014) The genome of the generalist plant pathogen Fusarium avenaceum is enriched with genes involved in redox, signaling and secondary metabolism. PLoS One 9(11):e112703. https://doi.org/10.1371/journal.pone.0112703 PMID 25409087.
111. Peng Z, Peng Z, Oliveira-Garcia E, Lin G, Hu Y, Dalby M, et al. (2019) Effector gene reshuffling involves dispensable mini-chromosomes in the wheat blast fungus. PLoS Genet 15(9):e1008272. https://doi.org/10.1371/journal.pgen.1008272 PMID 31513573.
112. He C, Lin G, Wei H, Tang H, White FF, Valent B, et al. (2020) Factorial estimating assembly base errors using k-mer abundance difference (KAD) between short reads and genome assembled sequences. NAR Genom Bioinform 2(3):lqaa075. https://doi.org/10.1093/nargab/lqaa075 PMID 33575622.
113. Sørensen T, Petersen C, Muurmann AT, Christiansen JV, Brundtø ML, Overgaard CK, et al. (2024) Apiospora arundinis, a panoply of carbohydrate-active enzymes and secondary metabolites. IMA Fungus 15(1):10. https://doi.org/10.1186/s43008-024-00141-0 PMID 38582937.
114. Sørensen T, Petersen C, Fechete LI, Hjerrild-Jensen GL, Aalborg T, Sørensen JL, et al. (2026) Analysis of 21 Apiospora genomes reveals a genus with tremendous synthesis potential for carbohydrate-active enzymes and secondary metabolites. BMC Genomics 27(1):469. https://doi.org/10.1186/s12864-026-12829-1 PMID 41957571.
115. Xie X, Zhao L, Song Y, Qiao Y, Wang ZX, Qi J. (2024) Genome-wide characterization and metabolite profiling of Cyathus olla: insights into the biosynthesis of medicinal compounds. BMC Genomics 25(1):618. https://doi.org/10.1186/s12864-024-10528-3 PMID 38890562.
116. Kusch S, Ibrahim HMM, Zanchetta C, Lopez-Roques C, Donnadieu C, Raffaele S. (2020) A Chromosome-Scale Genome Assembly Resource for Myriosclerotinia sulcatula Infecting Sedge Grass (Carex sp.). Mol Plant Microbe Interact 33(7):880-883. https://doi.org/10.1094/mpmi-03-20-0060-a PMID 32310704.
117. Zhang L, Wu R, Mur LAJ, Guo C, Zhao X, Meng H, et al. (2023) Assembly of high-quality genomes of the locoweed Oxytropis ochrocephala and its endophyte Alternaria oxytropis provides new evidence for their symbiotic relationship and swainsonine biosynthesis. Mol Ecol Resour 23(1):253-272. https://doi.org/10.1111/1755-0998.13695 PMID 35932461.
118. Huo J, Wang Y, Hao Y, Yao Y, Wang Y, Zhang K, et al. (2021) Genome Sequence Resource for Colletotrichum scovillei, the Cause of Anthracnose Disease of Chili. Mol Plant Microbe Interact 34(1):122-126. https://doi.org/10.1094/mpmi-03-20-0055-a PMID 33006530.
119. MacCready JS, Roggenkamp EM, Gdanetz K, Chilvers MI. (2023) Elucidating the Obligate Nature and Biological Capacity of an Invasive Fungal Corn Pathogen. Mol Plant Microbe Interact 36(7):411-424. https://doi.org/10.1094/mpmi-10-22-0213-r PMID 36853195.
120. Onetto CA, Ward CM, Varela C, Hale L, Schmidt SA, Borneman AR. (2025) Genetic and phenotypic diversity of wine-associated Hanseniaspora species. FEMS Yeast Res 25:foaf031. https://doi.org/10.1093/femsyr/foaf031 PMID 40498527.
121. Coelho MA, Ianiri G, David-Palma M, Theelen B, Goyal R, Narayanan A, et al. (2023) Frequent transitions in mating-type locus chromosomal organization in Malassezia and early steps in sexual reproduction. Proc Natl Acad Sci U S A 120(32):e2305094120. https://doi.org/10.1073/pnas.2305094120 PMID 37523560.
122. Collins JH, Young EM. (2023) Draft genome of the Ogataea polymorpha type strain CBS 4732. Microbiol Resour Announc 12(9):e0061122. https://doi.org/10.1128/mra.00611-22 PMID 37530527.
123. Bennis NX, Indudhar Hanji H, van den Broek M, Daran J-M. (2025) Chromosome level genome assembly and annotation of Hanseniaspora mollemarum CBS 18055 strain. Microbiol Resour Announc 14(3):e0100524. https://doi.org/10.1128/mra.01005-24 PMID 39878465.
124. Wan KH, Park S, Hess BM, Neff MJ, Booth BW, Celniker SE. (2020) Complete Genome Sequence of the Citrobacter freundii Type Strain. Microbiol Resour Announc 9(19):e00240-20. https://doi.org/10.1128/mra.00240-20 PMID 32381611.
125. Ryan AP, Groenewald M, Smith MT, Holohan C, Boekhout T, Wolfe KH, et al. (2024) Genome Analysis of a Newly Discovered Yeast Species, Hanseniaspora menglaensis. J Fungi (Basel) 10(3):180. https://doi.org/10.3390/jof10030180 PMID 38535189.
126. Igharo B, Byrne KP, Ghnewa H, Davey RP, Fubara A, Welc J, et al. (2022) Draft Genome Sequence of the Yeast Torulaspora quercuum Strain UCD657, Isolated from Soil in Ireland. Microbiol Resour Announc 11(11):e0095222. https://doi.org/10.1128/mra.00952-22 PMID 36214680.
127. Seth-Smith HMB, Büchler AC, Hinic V, Medinger M, Widmer AF, Egli A. (2020) Bloodstream infection with Candida kefyr/Kluyveromyces marxianus: case report and draft genome. Clin Microbiol Infect 26(4):522-524. https://doi.org/10.1016/j.cmi.2019.11.014 PMID 31759098.
128. Asadzadeh M, Alfouzan W, Parker JE, Meis JF, Kelly SL, Joseph L, et al. (2023) Molecular Characterization and Sterol Profiles Identify Nonsynonymous Mutations in ERG2 as a Major Mechanism Conferring Reduced Susceptibility to Amphotericin B in Candida kefyr. Microbiol Spectr 11(4):e0147423. https://doi.org/10.1128/spectrum.01474-23 PMID 37358415.
129. Vasyagin EA, Beletsky AV, Ivanova EV, Shalamitskiy MY, Mardanov AV, Ravin NV. (2025) Draft genome sequences of Schizosaccharomyces pombe strain I-540 isolated from grape must. Microbiol Resour Announc 14(2):e0113524. https://doi.org/10.1128/mra.01135-24 PMID 39727386.
130. Beletsky AV, Vasyagin EA, Shalamitskiy MY, Semenova KA, Ravin NV, Mardanov AV. (2026) Complete genome sequence of Lachancea thermotolerans strain L-84 isolated from Crimean vineyards. Microbiol Resour Announc 15(2):e0123125. https://doi.org/10.1128/mra.01231-25 PMID 41427716.
131. James SA, Ryan N, Baker DJ, Narbad A. (2026) Chromosome-level genome assembly of a kombucha isolate of Zygotorulaspora florentina. Microbiol Resour Announc 15(6):e0023226. https://doi.org/10.1128/mra.00232-26 PMID 42023874.
132. Turner A, Baker DJ, Tiwari SK, Haynes S, James SA, Nueno Palop C. (2026) Draft genome sequence of Barnettozyma sp. NCYC 4493 from a UK industrial source. Microbiol Resour Announc 15(10):e0027026. https://doi.org/10.1128/mra.00270-26 PMID 42678166.
133. Liem M, Jansen HJ, Dirks RP, Henkel CV, van Heusden GPH, Lemmers RJLF, et al. (2017) De novo whole-genome assembly of a wild type yeast isolate using nanopore sequencing. F1000Res 6:618. https://doi.org/10.12688/f1000research.11146.2 PMID 30135709.
134. Hodorová V, Brejová B, Lencseová K, Tomáška Ľ, Nosek J. (2026) Chromosome-level genome assembly of the yeast Insectozyma (Candida) corydali. Microbiol Resour Announc:e0100526. https://doi.org/10.1128/mra.01005-26 PMID 43076104.
135. Toyotome T, Yamamoto M, Horie M. (2019) Draft Genome Sequence of the Yeast Pichia manshurica YM63, a Participant in Secondary Fermentation of Ishizuchi-Kurocha, a Japanese Fermented Tea. Microbiol Resour Announc 8(27):e00528-19. https://doi.org/10.1128/mra.00528-19 PMID 31270197.
136. Brejová B, Hodorová V, Lichancová H, Peričková E, Šoucová VA, Sipiczki M, et al. (2023) Chromosome-Level Genome Assembly of the Yeast Candida verbasci. Microbiol Resour Announc 12(3):e0000523. https://doi.org/10.1128/mra.00005-23 PMID 36840572.
137. Jabeen K, Farooqi J, Simons LM, Hultquist JF, Lorenzo-Redondo R, Evans CT, et al. (2025) Scheffersomyces spartinae Fungemia among Pediatric Patients, Pakistan, 2020-2024. Emerg Infect Dis 31(8):1550-1560. https://doi.org/10.3201/eid3108.241604 PMID 40705006.
138. Lohith K, Anu-Appaiah KA. (2018) Antagonistic effect of Saccharomyces cerevisiae KTP and Issatchenkia occidentalis ApC on hyphal development and adhesion of Candida albicans. Med Mycol 56(8):1023-1032. https://doi.org/10.1093/mmy/myx156 PMID 29340656.
139. Kunyeit L, Kurrey NK, Anu-Appaiah KA, Rao RP. (2019) Probiotic Yeasts Inhibit Virulence of Non-albicans Candida Species. mBio 10(5):e02307-19. https://doi.org/10.1128/mbio.02307-19 PMID 31615960.
140. Kunyeit L, Kurrey NK, Anu-Appaiah KA, Rao RP. (2021) Secondary Metabolites from Food-Derived Yeasts Inhibit Virulence of Candida albicans. mBio 12(4):e0189121. https://doi.org/10.1128/mbio.01891-21 PMID 34399611.
141. Collins JH, Kunyeit L, Weintraub S, Sharma N, White C, Haq N, et al. (2023) Genetic basis for probiotic yeast phenotypes revealed by nanopore sequencing. G3 (Bethesda) 13(8):jkad093. https://doi.org/10.1093/g3journal/jkad093 PMID 37103477.
142. Heneghan PG, Ryan AP, Ó Cinnéide E, Davies J, Bracken C, Ogundipe V, et al. (2024) Draft genome sequence of the yeast Schwanniomyces capriottii strain UCD805, isolated from soil in Ireland. Microbiol Resour Announc 13(3):e0107323. https://doi.org/10.1128/mra.01073-23 PMID 38315016.
143. Jeon MS, Jeong DM, Doh H, Kang HA, Jung H, Eyun SI. (2023) A practical comparison of the next-generation sequencing platform and assemblers using yeast genome. Life Sci Alliance 6(4):e202201744. https://doi.org/10.26508/lsa.202201744 PMID 36746534.
144. Arumugam K, Ho S, Bessarab I, Goh FQY, Haryono MAS, Santillan E, et al. (2026) Draft genome of a member of ascomycotal fungal genus Pseudopithomyces (family Didymosphaeriaceae). Microbiol Resour Announc 15(1):e0017323. https://doi.org/10.1128/mra.00173-23 PMID 41288072.
145. Marcet-Houben M, Księżopolska E, Gabaldón T. (2024) Chromosome level assemblies of Nakaseomyces (Candida) bracarensis uncover two distinct clades and define its adhesin repertoire. BMC Genomics 25(1):1053. https://doi.org/10.1186/s12864-024-10979-8 PMID 39511470.
146. James SA, Baker DJ, Uyl C, Carding SR, Buscaino A. (2026) Draft genome sequence of a human isolate of Taiozyma onychis. Microbiol Resour Announc 15(9):e0076726. https://doi.org/10.1128/mra.00767-26 PMID 42599089.
147. Collins JH, Cosio A, Brogan G, Chico L, Rozen A, Thomson E, et al. (2023) Isolation and sequencing of the spoilage yeast Kregervanrija delftensis. Microbiol Resour Announc 12(10):e0039723. https://doi.org/10.1128/mra.00397-23 PMID 37712689.
148. Badrane H, Cheng S, Dupont CL, Hao B, Driscoll E, Morder K, et al. (2023) Genotypic diversity and unrecognized antifungal resistance among populations of Candida glabrata from positive blood cultures. Nat Commun 14(1):5918. https://doi.org/10.1038/s41467-023-41509-x PMID 37739935.
149. Papaioannou IA, Dutreux F, Peltier FA, Maekawa H, Delhomme N, Bardhan A, et al. (2021) Sex without crossing over in the yeast Saccharomycodes ludwigii. Genome Biol 22(1):303. https://doi.org/10.1186/s13059-021-02521-w PMID 34732243.
150. Don A, Byrne KP, Alqaderi F, Mazhova A, O'Leary Chaney B, Redmond S, et al. (2022) Draft Genome Sequence of the Yeast Blastobotrys aristata Strain UCD613, Isolated from Soil in Ireland. Microbiol Resour Announc 11(11):e0095722. https://doi.org/10.1128/mra.00957-22 PMID 36222698.
151. Gounot JS, Neuvéglise C, Freel KC, Devillers H, Piškur J, Friedrich A, et al. (2020) High Complexity and Degree of Genetic Variation in Brettanomyces bruxellensis Population. Genome Biol Evol 12(6):795-807. https://doi.org/10.1093/gbe/evaa077 PMID 32302403.
152. Loegler V, Runge JN, Eberlein C, Peltier É, Harrouard J, Miot-Sertier C, et al. (2025) Whole-genome sequencing of 1,060 Brettanomyces bruxellensis isolates reveals significant phenotypic impact of acquired subgenomes in allopolyploids. Nat Commun 16(1):5500. https://doi.org/10.1038/s41467-025-60706-4 PMID 40595487.
153. James SA, Ryan N, Baker DJ, Narbad A. (2026) Chromosome-level genome assembly of a kombucha isolate of Kregervanrija fluxuum. Microbiol Resour Announc 15(11):e0099226. https://doi.org/10.1128/mra.00992-26 PMID 42820685.
154. Mixão V, Del Olmo V, Hegedűsová E, Saus E, Pryszcz L, Cillingová A, et al. (2022) Genome analysis of five recently described species of the CUG-Ser clade uncovers Candida theae as a new hybrid lineage with pathogenic potential in the Candida parapsilosis species complex. DNA Res 29(2):dsac010. https://doi.org/10.1093/dnares/dsac010 PMID 35438177.
155. Heneghan PG, O'Neill R, Osinovskaia U, Ryan AP, Sebastian E, Silitrari-Chen F, et al. (2026) Genome sequence of the yeast Candida solani UCD2211 isolated from soil in Ireland. Microbiol Resour Announc 15(3):e0140925. https://doi.org/10.1128/mra.01409-25 PMID 41660824.
156. Liao Y, Gao IH, Kusakabe T, Lin WY, Grier A, Pan X, et al. (2024) Fungal symbiont transmitted by free-living mice promotes type 2 immunity. Nature 636(8043):697-704. https://doi.org/10.1038/s41586-024-08213-2 PMID 39604728.
157. Mixão V, Saus E, Hansen AP, Lass-Florl C, Gabaldón T. (2019) Genome Assemblies of Two Rare Opportunistic Yeast Pathogens: Diutina rugosa (syn. Candida rugosa) and Trichomonascus ciferrii (syn. Candida ciferrii). G3 (Bethesda) 9(12):3921-3927. https://doi.org/10.1534/g3.119.400762 PMID 31575637.
158. Heneghan PG, Ryan AP, Bergin SA, Caka M, Coughlan A, Decuseara J, et al. (2025) Genome sequence of the yeast Cyberlindnera sylvatica UCD1060, isolated from soil in Ireland. Microbiol Resour Announc 14(4):e0116224. https://doi.org/10.1128/mra.01162-24 PMID 40130933.
159. Kralova JS, Fidel L, Donic C, Ben-Dor S, Jung S. (2024) Draft genome of Kazachstania heterogenica var. weizmannii, a commensal fungus of the mouse digestive tract. Microbiol Resour Announc 13(4):e0011524. https://doi.org/10.1128/mra.00115-24 PMID 38501775.
160. Sekeresova Kralova J, Donic C, Dassa B, Livyatan I, Jansen PM, Ben-Dor S, et al. (2024) Competitive fungal commensalism mitigates candidiasis pathology. J Exp Med 221(5):e20231686. https://doi.org/10.1084/jem.20231686 PMID 38497819.
161. Bigey F, Menatong Tene X, Wessner M, Pradal M, Aury JM, Cruaud C, et al. (2024) Differential adaptation of the yeast Candida anglica to fermented food. Food Microbiol 123:104584. https://doi.org/10.1016/j.fm.2024.104584 PMID 39038890.
162. Bigey F, Wessner M, Pradal M, Cruaud C, Aury JM, Neuvéglise C. (2026) DNA transposon expansion drives genome plasticity in Diutina catenulata. Nat Commun 17(1):8285. https://doi.org/10.1038/s41467-026-74608-6 PMID 42399237.
163. Osborne M, Aherne SJ, Bergin SA, Flannery E, Hession C, Jordan T, et al. (2026) Genome sequence of the yeast Candida sake UCD2293, isolated from soil in Ireland. Microbiol Resour Announc 15(4):e0141025. https://doi.org/10.1128/mra.01410-25 PMID 41837622.
164. Zang X, Ke W, Wang L, Wu H, Huang Y, Deng H, et al. (2022) Molecular epidemiology and microbiological characteristics of Cryptococcus gattii VGII isolates from China. PLoS Negl Trop Dis 16(2):e0010078. https://doi.org/10.1371/journal.pntd.0010078 PMID 35196319.
165. Tonon E, Cecchetto R, Carrera M, Sorrentino A, Zeni G, Turri G, et al. (2025) Chromosomal-level assembly of Magnusiomyces clavatus: novel genetic insights on an emerging fungal pathogen. G3 (Bethesda) 15(11):jkaf201. https://doi.org/10.1093/g3journal/jkaf201 PMID 40902102.
166. LIU X, Tsai C, Coelho MA, Ottum E, Gostincar C, Turchetti B, et al. (2025) Genomic plasticity of the mating-type loci underlies reproductive strategy transitions in  Rhodotorula  yeasts. bioRxiv. https://doi.org/10.1101/2025.09.11.675505 Preprint.
167. Coelho MA, David-Palma M, Marincowitz S, Aylward J, Pham NQ, Yurkov AM, et al. (2025) The complex evolution and genomic dynamics of mating-type loci in Cryptococcus and Kwoniella. PLoS Biol 23(10):e3003417. https://doi.org/10.1371/journal.pbio.3003417 PMID 41042803.
168. Kim JS, Seo CW, Lim YW. (2025) Draft genome sequences of five glacial fungi from Styx Glacier, Antarctica. Microbiol Resour Announc 14(4):e0117524. https://doi.org/10.1128/mra.01175-24 PMID 40013813.
169. Liber JA, Coelho MA, He S. (2026) Aimea  gen. nov. defines a novel plant-associated yeast genus in  Microbotryomycetes  with three novel species. bioRxiv. https://doi.org/10.64898/2026.04.08.717246 Preprint.
170. Crestana GS, Taniguti LM, Dos Santos CP, Benevenuto J, Ceresini PC, Carvalho G, et al. (2021) Complete Chromosome-Scale Genome Sequence Resource for Sporisorium panici-leucophaei, the Causal Agent of Sourgrass Smut Disease. Mol Plant Microbe Interact 34(4):448-452. https://doi.org/10.1094/mpmi-08-20-0218-a PMID 33369501.
171. Xu C, Chen H, Gleason ML, Xu JR, Liu H, Zhang R, et al. (2016) Peltaster fructicola genome reveals evolution from an invasive phytopathogen to an ectophytic parasite. Sci Rep 6:22926. https://doi.org/10.1038/srep22926 PMID 26964666.
172. Ilyukhin E, Nguyen HDT, Castle AJ, Ellouze W. (2023) Cytospora paraplurivora sp. nov. isolated from orchards with fruit tree decline syndrome in Ontario, Canada. PLoS One 18(1):e0279490. https://doi.org/10.1371/journal.pone.0279490 PMID 36630368.
173. Gouka L, Serra I Melendez C, Vardazaryan N, Nor Nielsen K, Riber L, Hestbjerg Hansen L, et al. (2026) Genomic insights into adaptative traits of phyllosphere yeasts. Environ Microbiome 21(1):21. https://doi.org/10.1186/s40793-025-00839-7 PMID 41484934.
174. Torres-Cruz TJ, Billingsley Tobias TL, Almatruk M, Hesse CN, Kuske CR, Desirò A, et al. (2017) Bifiguratus adelaidae, gen. et sp. nov., a new member of Mucoromycotina in endophytic and soil-dwelling habitats. Mycologia 109(3):363-378. https://doi.org/10.1080/00275514.2017.1364958 PMID 28876195.
175. Anand R, Ma Q, Tamayo D, Paul G, Helmstetter N, Sun S, et al. (2026) Genomic hallmarks of parasexual reproduction in three hybrid groups of the human pathogen  Cryptococcus neoformans. bioRxiv. https://doi.org/10.64898/2026.05.28.728413 Preprint.
176. Priest SJ, Coelho MA, Mixão V, Clancey SA, Xu Y, Sun S, et al. (2021) Factors enforcing the species boundary between the human pathogens Cryptococcus neoformans and Cryptococcus deneoformans. PLoS Genet 17(1):e1008871. https://doi.org/10.1371/journal.pgen.1008871 PMID 33465111.
177. Hirao AS, Imai R, Endoh R, Ohkuma M, Degawa Y. (2019) Draft Genome Sequence of Novel Metschnikowia sp. Strain JCM 33374, a Nectar Yeast Isolated from a Bumblebee. Microbiol Resour Announc 8(37):e00704-19. https://doi.org/10.1128/mra.00704-19 PMID 31515343.
178. Mohseni A, Nia RG, Tafrishi A, López ML, Liu XZ, Stajich JE, et al. (2025) Kingdom-wide CRISPR guide design with ALLEGRO. Nucleic Acids Res 53(15):gkaf783. https://doi.org/10.1093/nar/gkaf783 PMID 40829801.
179. Schwiesow MJW, Farinella LA, Ruzic M, Leinas JT, Elde NC, Hilbert ZA. (2025) Distinct routes to thermotolerance in the fungal pathogen Cryptococcus neoformans. Genetics 231(3):iyaf165. https://doi.org/10.1093/genetics/iyaf165 PMID 40839773.
180. Coelho MA, David-Palma M, Kachalkin AV, Kolařík M, Turchetti B, Sampaio JP, et al. (2025) Genomic and phenotypic insights into the expanding phylogenetic landscape of the Cryptococcus genus. PLoS Genet 21(11):e1011945. https://doi.org/10.1371/journal.pgen.1011945 PMID 41212923.
181. Hodorová V, Lichancová H, Zubenko S, Sienkiewicz K, Penir SMU, Afanasyev P, et al. (2019) Genome Sequence of the Yeast Saprochaete ingens CBS 517.90. Microbiol Resour Announc 8(50):e01366-19. https://doi.org/10.1128/mra.01366-19 PMID 31831616.
182. Xue X, Tang W, Zang X, Ke W, Liu Y, Li Z, et al. (2021) Cryptococcus gattii VGI Subtypes: Geographical Distribution, Molecular Traits, and Virulence Difference. Research Square. https://doi.org/10.21203/rs.3.rs-942229/v1 Preprint.
183. Kumar KK, Deeba F, Sauraj, Negi YS, Gaur NA. (2020) Harnessing pongamia shell hydrolysate for triacylglycerol agglomeration by novel oleaginous yeast Rhodotorula pacifica INDKK. Biotechnol Biofuels 13:175. https://doi.org/10.1186/s13068-020-01814-9 PMID 33088345.
184. Ryan A, Ó Cinnéide E, Bergin SA, Alhajeri G, Almotawaa H, Daly I, et al. (2021) Draft Genome Sequence of a Diploid and Hybrid Candida Strain, Candida sanyaensis UCD423, Isolated from Compost in Ireland. Microbiol Resour Announc 10(38):e0076121. https://doi.org/10.1128/mra.00761-21 PMID 34553994.
185. Rutter B, Herrera MA, Perez Ortiz G, Greco C, Ashley B, Deng H, et al. (2026) Evolution, structure and function of the putative biosynthetic gene cluster of the fungal secondary metabolite myriocin, a potent inhibitory sphingolipid. Commun Biol 9(1):1249. https://doi.org/10.1038/s42003-026-10708-9 PMID 42469455.
186. Brand A, Rutter B, Herrera M, Perez-Ortiz G, Greco C, Ashley B, et al. (2025) Evolution, structure and function of the biosynthetic gene cluster of myriocin, a potent inhibitory sphingolipid. Research Square. https://doi.org/10.21203/rs.3.rs-6881806/v1 Preprint.
187. Dhar J, Amoah PB, Loeven NA, Hogan DA, Stajich JE. (2026) Draft genome sequence of basidiomycete yeast Rhodotorula mucilaginosa DH4148 from a patient with fungemia. Microbiol Resour Announc 15(11):e0082126. https://doi.org/10.1128/mra.00821-26 PMID 42788761.
188. Okrasińska A, Furman M, Lisiak J, Michalik A, Pawłowska J. (2026) Characterization of facultative yet endohyphal interaction between Umbelopsis and Paraburkholderia. BMC Genomics 27(1):718. https://doi.org/10.1186/s12864-026-13055-5 PMID 42321606.
189. Cherdantsev IA, Poliakova AN, Silantyev AS, Kazakova VD, Samojlova AD, Polyakov NB, et al. (2026) Characterization of a Collection of Natural Oleogenic Yeasts to Identify Promising Producers of Food Oil Analogues. Int J Mol Sci 27(2):578. https://doi.org/10.3390/ijms27020578 PMID 41596230.
190. Kaur A, Mahanto S, Bashir G, Malik M, Fomda BA, Sameem F, et al. (2026) Dermatophytosis beyond Trichophyton indotineae: genomic characterization of rare keratinophilic fungi Myriodontium keratinophilum and Aphanoascus verrucosus in North India. Microbiol Spectr 14(11):e0108726. https://doi.org/10.1128/spectrum.01087-26 PMID 42788722.
191. Dirks AC, Vecchi M, Orozco-Quime M, Schwarz E, Calhim S, James TY. (2026) Rediscovery of the tardigrade pathogen Sorochytrium milnesiophthora, a blastoclad boasting the longest-known fungal internal transcribed spacer. Mycologia 118(3):623-637. https://doi.org/10.1080/00275514.2025.2611368 PMID 41801862.
192. Lucotte EA, Jay P, Rougemont Q, Boyer L, Cornille AA, Snirc A, et al. (2024) Repeated loss of function at HD mating-type genes and of recombination suppression without mating-type locus linkage in anther-smut fungi. bioRxiv:2024.03.03.583181. https://doi.org/10.1101/2024.03.03.583181 PMID 38496565. Preprint.
193. Lucotte EA, Jay P, Rougemont Q, Boyer L, Cornille A, Snirc A, et al. (2025) Repeated loss of function at HD mating-type genes and of recombination in anther-smut fungi. Nat Commun 16(1):4962. https://doi.org/10.1038/s41467-025-60222-5 PMID 40436846.
194. Baruri S, Shamsudeen N, Lackey ACR, Ham JP, Perlin MH. (2026) Comparative Analysis of Lifecycle-Dependent A to I RNA Editing in Three Members of the Microbotryum violaceum Fungal Complex. J Fungi (Basel) 12(9):641. https://doi.org/10.3390/jof12090641 PMID 42783936.
195. Gai P, Liu J, Wang J, Bai Y, Meng W, Xu L. (2026) Plant growth promotion and biocontrol potential of Parametarhizium and its genomic adaptations for cross-kingdom colonization. Pest Manag Sci 82(2):1998-2008. https://doi.org/10.1002/ps.70354 PMID 41220092.
196. Dumigan CR, Maddock S, Bray-Stone D, Deyholos MK. (2023) Hybrid Genome Assembly of Berkeleyomyces rouxiae, an Emerging Cannabis Fungal Pathogen Causing Black Root Rot in an Aeroponic Facility. Plant Dis 107(9):2679-2686. https://doi.org/10.1094/pdis-11-22-2690-re PMID 36774565.
197. Vellozo-Echevarría T, Klusener JX, Braat M, Braat N, Beijen EPW, Meyer AS, et al. (2026) Draft genome sequences of three Rhizopus strains relevant for solid-state food fermentation. Microbiol Resour Announc:e0078126. https://doi.org/10.1128/mra.00781-26 PMID 42975048.
198. Mano J, Sushida H, Tanaka T, Naito K, Naito K, Ono H, et al. (2023) Extracellular oil production by Rhodotorula paludigena BS15 for biorefinery without complex downstream processes. Appl Microbiol Biotechnol 107(22):6799-6809. https://doi.org/10.1007/s00253-023-12762-3 PMID 37725141.
199. Cuomo CA, Shea T, Nguyen T, Ashton P, Perfect J, Le T. (2020) Complete Genome Sequences for Two Talaromyces marneffei Clinical Isolates from Northern and Southern Vietnam. Microbiol Resour Announc 9(2):e01367-19. https://doi.org/10.1128/mra.01367-19 PMID 31919177.
200. Gluck-Thaler E, Forsythe A, Puerner C, Gutierrez-Perez C, Stajich JE, Croll D, et al. (2025) Giant transposons promote strain heterogeneity in a major fungal pathogen. mBio 16(6):e0109225. https://doi.org/10.1128/mbio.01092-25 PMID 40353686.
201. Bennett PI, Bair ZJ, Bradshaw AJ, Stamets P. (2026) Genomic Characterization of the Endangered Medicinal Polypore Agarikon (  Laricifomes officinalis  syn.  Fomitopsis officinalis  ). bioRxiv. https://doi.org/10.64898/2026.06.01.728891 Preprint.
202. Bennett PI, Bair ZJ, Bradshaw AJ, Stamets P. (2026) Genomic characterization of the endangered medicinal polypore agarikon (Laricifomes officinalis syn. Fomitopsis officinalis). G3 (Bethesda) 16(11):jkag237. https://doi.org/10.1093/g3journal/jkag237 PMID 42641138.
203. Shin SC, Nguyen DL, Jeong C, Lee YM, Lee JH, Han SJ, et al. (2025) Genomic resources of Cold-adapted Mrakia yeasts and their potential biotechnological applications. Sci Rep 15(1):45032. https://doi.org/10.1038/s41598-025-29037-8 PMID 41430081.
204. Davolos D, Pietrangeli B, Persiani AM, Maggi O. (2019) Victoriomyces antarcticus gen. nov., sp. nov., a distinct evolutionary lineage of the Cephalothecaceae (Ascomycota) based on sequence-based phylogeny and morphology. Int J Syst Evol Microbiol 69(4):1099-1110. https://doi.org/10.1099/ijsem.0.003275 PMID 30767849.
205. Qi Y, Guo S, Liu Z, Wu J, Sheng H, Chen L, et al. (2026) Pan-genome based on chromosome sequences of wild and cultivated Agaricus bisporus. Sci Data 13(1):1280. https://doi.org/10.1038/s41597-026-07459-x PMID 42236495.
206. Steenwyk JL, Knowles S, Bastos RW, Balamurugan C, Rinker D, Mead ME, et al. (2024) Evolutionary origin and population diversity of a cryptic hybrid pathogen. Nat Commun 15(1):8412. https://doi.org/10.1038/s41467-024-52639-1 PMID 39333551.
207. Will I, Das B, Trinh T, Brachmann A, Ohm RA, de Bekker C. (2020) Genetic Underpinnings of Host Manipulation by Ophiocordyceps as Revealed by Comparative Transcriptomics. G3 (Bethesda) 10(7):2275-2296. https://doi.org/10.1534/g3.120.401290 PMID 32354705.
208. Will I, Attardo GM, de Bekker C. (2023) Multiomic interpretation of fungus-infected ant metabolomes during manipulated summit disease. Sci Rep 13(1):14363. https://doi.org/10.1038/s41598-023-40065-0 PMID 37658067.
209. Grinevich D, Kompathoum O, Li J, Turissini DA, Kelly P, Sutherland M, et al. (2026) Telomere-to-telomere assemblies of Paracoccidioides genomes. Genetics 233(2):iyag082. https://doi.org/10.1093/genetics/iyag082 PMID 41999409.
210. Muñoz JF, Farrer RA, Desjardins CA, Gallo JE, Sykes S, Sakthikumar S, et al. (2016) Genome Diversity, Recombination, and Virulence across the Major Lineages of Paracoccidioides. mSphere 1(5):e00213-16. https://doi.org/10.1128/msphere.00213-16 PMID 27704050.
211. Maxwell CS, Mattox K, Turissini DA, Teixeira MM, Barker BM, Matute DR. (2019) Gene exchange between two divergent species of the fungal human pathogen, Coccidioides. Evolution 73(1):42-58. https://doi.org/10.1111/evo.13643 PMID 30414183.
212. Misas E, Gómez OM, Botero V, Muñoz JF, Teixeira MM, Gallo JE, et al. (2020) Updates and Comparative Analysis of the Mitochondrial Genomes of Paracoccidioides spp. Using Oxford Nanopore MinION Sequencing. Front Microbiol 11:1751. https://doi.org/10.3389/fmicb.2020.01751 PMID 32849380.
213. Roberto TN, de Carvalho JA, Beale MA, Hagen F, Fisher MC, Hahn RC, et al. (2021) Exploring genetic diversity, population structure, and phylogeography in Paracoccidioides species using AFLP markers. Stud Mycol 100:100131. https://doi.org/10.1016/j.simyco.2021.100131 PMID 34934463.
214. Lorenzini Campos MN, Amadio AF, Irazoqui JM, Acevedo RM, Rojas FD, Corredor Sanguña LH, et al. (2024) Applying nanopore sequencing technology in Paracoccidioides sp.: a high-quality DNA isolation method for next-generation genomic studies. Microb Genom 10(10). https://doi.org/10.1099/mgen.0.001302 PMID 39432409.
215. Agirrezabala Z, Otamendi A, Liébana R, Azkargorta M, Perez-Cruz C, Dueñas MT, et al. (2025) Phenotypic and omics analyses of the Sordariomycetes Marquandomyces marquandii and Albophoma yamanashiensis isolated from estuarine sediments. mSystems 10(9):e0062525. https://doi.org/10.1128/msystems.00625-25 PMID 40778765.
216. Powell D, Jones A, Jackson N, Kaur P, Bar I, Schwessinger B, et al. (2021) Genome Sequence of the Fungus Nannizziopsis barbatae, an Emerging Reptile Pathogen. Microbiol Resour Announc 10(1):e01213-20. https://doi.org/10.1128/mra.01213-20 PMID 33414335.
217. Yacoub MN, Stajich JE. (2025) Comparative Genomics Reveals Intra and Inter Species Variation in the Pathogenic Fungus Batrachochytrium dendrobatidis. Genome Biol Evol 17(6):evaf114. https://doi.org/10.1093/gbe/evaf114 PMID 40462382.
218. Proaño-Cuenca F, Carrera-Lopez D, Luster D, Zeller K, Cardwell K. (2023). Genome Sequence Resources for Five Isolates of Coniothyrium glycines, Causal Pathogen of Red Leaf Blotch of Soybeans. PhytoFrontiers 3(2):452-455. https://doi.org/10.1094/phytofr-10-22-0113-a
219. Hill R, Levicky Q, Pitsillides F, Junnonen A, Arrigoni E, Bonnin JM, et al. (2023) Tapping Culture Collections for Fungal Endophytes: First Genome Assemblies for Three Genera and Five Species in the Ascomycota. Genome Biol Evol 15(3):evad038. https://doi.org/10.1093/gbe/evad038 PMID 36881851.
220. Vittorelli N, Snirc A, Levert E, Gautier V, Lalanne C, De Filippo E, et al. (2022) Stepwise recombination suppression around the mating-type locus in the fungus  Schizothecium tetrasporum  (Ascomycota, Sordariales). bioRxiv. https://doi.org/10.1101/2022.07.20.500756 Preprint.
221. Vittorelli N, Rodríguez de la Vega RC, Snirc A, Levert E, Gautier V, Lalanne C, et al. (2023) Stepwise recombination suppression around the mating-type locus in an ascomycete fungus with self-fertile spores. PLoS Genet 19(2):e1010347. https://doi.org/10.1371/journal.pgen.1010347 PMID 36763677.
222. De Filippo E, Chahine E, Legendre-Despas J, Snirc A, Labat A, Michel P, et al. (2026) Stepwise recombination suppression around the mating-type locus associated with a diploid-like life cycle in Schizothecium fungi. Mol Biol Evol 43(1):msaf325. https://doi.org/10.1093/molbev/msaf325 PMID 41381385.
223. De Filippo E, Chahine E, Legendre--Despas J, Snirc A, Labat A, Michel P, et al. (2025) Stepwise recombination suppression around the mating-type locus associated with a diploid-like life cycle in  Schizothecium  fungi. bioRxiv. https://doi.org/10.1101/2025.04.18.645578 Preprint.
224. Vogan AA, Ament-Velásquez SL, Granger-Farbos A, Svedberg J, Bastiaans E, Debets AJ, et al. (2019) Combinations of Spok genes create multiple meiotic drivers in Podospora. Elife 8:e46454. https://doi.org/10.7554/elife.46454 PMID 31347500.
225. Vogan AA, Ament-Velásquez SL, Bastiaans E, Wallerman O, Saupe SJ, Suh A, et al. (2021) The Enterprise, a massive transposon carrying Spok meiotic drive genes. Genome Res 31(5):789-798. https://doi.org/10.1101/gr.267609.120 PMID 33875482.
226. Hartmann FE, Ament-Velásquez SL, Vogan AA, Gautier V, Le Prieur S, Berramdane M, et al. (2021) Size Variation of the Nonrecombining Region on the Mating-Type Chromosomes in the Fungal Podospora anserina Species Complex. Mol Biol Evol 38(6):2475-2492. https://doi.org/10.1093/molbev/msab040 PMID 33555341.
227. Shyong J, Tran Huynh QD, Dziedzic S, Aguirre E, Rabot C, Yuan B, et al. (2025) Activation of the Trichodimerol Pathway through Deletion of mcrA in Marine Penicillium rubens YAP001. ACS Chem Biol 20(4):823-829. https://doi.org/10.1021/acschembio.4c00761 PMID 40097246.
228. Fischer NM, Dumville I, Nabholz B, Zhelyazkova V, Stecker RM, Blomberg AS, et al. (2025) Two distinct host-specialized fungal species cause white-nose disease in bats. Nature 642(8069):1034-1040. https://doi.org/10.1038/s41586-025-09060-5 PMID 40437097.
229. Koike ST, Ruiz MF, Gutierrez O, Stanghellini H, Rashidi M, Guerrero J, et al. (2026) Characterization, Epidemiology, and Host Range of Alternaria solani f. sp. lactucae, the Causal Pathogen of Alternaria leaf spot of lettuce. Plant Dis:PDIS03260493RE. https://doi.org/10.1094/pdis-03-26-0493-re PMID 43033574.
230. Mushyakhwo K, Nai Y-S. (2026) Draft genome assemblies of two Beauveria bassiana strains from Taiwan using the hybrid assembly approach. Microbiol Resour Announc 15(1):e0115125. https://doi.org/10.1128/mra.01151-25 PMID 41294330.
231. Courtine D, Provaznik J, Reboul J, Blanc G, Benes V, Ewbank JJ. (2020) Long-read only assembly of Drechmeria coniospora genomes reveals widespread chromosome plasticity and illustrates the limitations of current nanopore methods. Gigascience 9(9):giaa099. https://doi.org/10.1093/gigascience/giaa099 PMID 32947622.
232. Lin HY, Chen YJ, Mushyakhwo K, Nai YS. (2025) Establishment of a Chilli Thrips (Scirtothrips dorsalis Hood) Rearing System for Virulence Screening of Entomopathogenic Fungi. J Vis Exp(221). https://doi.org/10.3791/68600 PMID 40758605.
233. Makarova KS, Blackburne B, Wolf YI, Nikolskaya A, Karamycheva S, Espinoza M, et al. (2022) Phylogenomic analysis of the diversity of graspetides and proteins involved in their biosynthesis. Biol Direct 17(1):7. https://doi.org/10.1186/s13062-022-00320-2 PMID 35313954.
234. Malhotra N, Oh S, Finin P, Medrano J, Andrews J, Goodwin M, et al. (2024) Environmental fungi target thiol homeostasis to compete with Mycobacterium tuberculosis. PLoS Biol 22(12):e3002852. https://doi.org/10.1371/journal.pbio.3002852 PMID 39625876.
235. Yang M, Yan F, Ma Q, Zhang Y, Yang B, Guo Y, et al. (2026) Chromosome-level de novo assembly of the nuclear and mitochondrial genomes of Arcopilus aureus, a filamentous fungus with multifaceted ecological and economic roles. Sci Data 13(1):1264. https://doi.org/10.1038/s41597-026-07525-4 PMID 42230667.
236. Lu Y, Xiao Z, Xiong Y, Yan J, Chen W, Tang Q, Zhang J, Xie G. (2023). Genome Sequence Resource of Alternaria alternata DZ Causing Tobacco Brown Spot. PhytoFrontiers 3:898-901. https://doi.org/10.1094/PHYTOFR-06-23-0070-A
237. Paudel R, Muzhinji N, Pandey A, Panthee DR, Dean RA, Louws FJ, et al. (2025) Genome assembly and comparative analysis of Alternaria Linariae reveal novel genes associated with host colonization and virulence. BMC Genomics 26(1):638. https://doi.org/10.1186/s12864-025-11819-z PMID 40624476.
238. Ament-Velásquez SL, Vogan AA, Wallerman O, Hartmann FE, Gautier V, Silar P, et al. (2024) High-Quality Genome Assemblies of 4 Members of the Podospora anserina Species Complex. Genome Biol Evol 16(3):evae034. https://doi.org/10.1093/gbe/evae034 PMID 38386982.
239. Ament-Velásquez SL, Vogan AA, Wallerman O, Hartmann F, Gautier V, Silar P, et al. (2023) High-quality genome assemblies of four members of the  Podospora anserina  species complex. bioRxiv. https://doi.org/10.1101/2023.10.24.563784 Preprint.
240. Nirma C, Eparvier V, Stien D. (2015) Antibacterial ilicicolinic acids C and D and ilicicolinal from Neonectria discophora SNB-CN63 isolated from a termite nest. J Nat Prod 78(1):159-162. https://doi.org/10.1021/np500080m PMID 25478997.
241. Sorres J, Sabri A, Brel O, Stien D, Eparvier V. (2018) Ilicicolinic acids and ilicicolinal derivatives from the fungus Neonectria discophora SNB-CN63 isolated from the nest of the termite Nasutitermes corniger found in French Guiana show antimicrobial activity. Phytochemistry 151:69-77. https://doi.org/10.1016/j.phytochem.2018.04.003 PMID 29674105.
242. Hebra T, Eparvier V, Touboul D. (2020) Atmospheric pressure photoionization versus electrospray for the dereplication of highly conjugated natural products using molecular networks. J Chromatogr A 1630:461533. https://doi.org/10.1016/j.chroma.2020.461533 PMID 32950817.
243. Hebra T, Pollet N, Touboul D, Eparvier V. (2022) Combining OSMAC, metabolomic and genomic methods for the production and annotation of halogenated azaphilones and ilicicolins in termite symbiotic fungi. Sci Rep 12(1):17310. https://doi.org/10.1038/s41598-022-22256-3 PMID 36243836.
244. Fonseca LM, Parreiras LS, Murakami MT. (2020) Rational engineering of the Trichoderma reesei RUT-C30 strain into an industrially relevant platform for cellulase production. Biotechnol Biofuels 13:93. https://doi.org/10.1186/s13068-020-01732-w PMID 32461765.
245. Santos CA, Morais MAB, Mandelli F, Lima EA, Miyamoto RY, Higasi PMR, et al. (2025) A metagenomic 'dark matter' enzyme catalyses oxidative cellulose conversion. Nature 639(8056):1076-1083. https://doi.org/10.1038/s41586-024-08553-z PMID 39939775.
246. Yoshioka I, Takahashi H, Kusuya Y, Yaguchi T, Kirimura K. (2020) Draft Genome Sequence of Aspergillus tubingensis WU-2223L, a Citric Acid-Producing Filamentous Fungus Belonging to Aspergillus Section Nigri. Microbiol Resour Announc 9(33):e00702-20. https://doi.org/10.1128/mra.00702-20 PMID 32817151.
247. Samaddar A, Mendonsa JM, S N, Rudramurthy SM, Pamidimukkala U, Kindo AJ. (2025) High-quality genome assemblies provide new insights into the genomic architecture, adaptation, and virulence of neurotropic dematiaceous fungi implicated in cerebral phaeohyphomycosis. Med Mycol 63(12):myaf108. https://doi.org/10.1093/mmy/myaf108 PMID 41258861.
248. Lu N, Chen X, Pan Z, Cai L, Cao Y. (2022) Characterization of the complete mitochondrial genome of Cercospora nicotianae (Ellis & Everh, 1893) (Dothideomycetes: Capnodiales). Mitochondrial DNA B Resour 7(1):130-131. https://doi.org/10.1080/23802359.2021.2013745 PMID 34993336.
249. Yoshioka I, Fahal AH, Sow D, Kaneko S, Mori Y, Ban S, et al. (2025) Simultaneous Detection of Four Madurella Species Using Loop-Mediated Isothermal Amplification (LAMP) for Eumycetoma Diagnosis. Mycopathologia 190(6):105. https://doi.org/10.1007/s11046-025-01019-4 PMID 41152542.
250. Nguyen NH, Tamura T, Shimizu K. (2022) Draft Genome Sequence of Purpureocillium takamizusanense, a Potential Bioinsecticide. Microbiol Resour Announc 11(7):e0026822. https://doi.org/10.1128/mra.00268-22 PMID 35762872.
251. Venice F, Davolos D, Spina F, Poli A, Prigione VP, Varese GC, et al. (2020) Genome Sequence of Trichoderma lixii MUT3171, A Promising Strain for Mycoremediation of PAH-Contaminated Sites. Microorganisms 8(9):E1258. https://doi.org/10.3390/microorganisms8091258 PMID 32825267.
252. Davolos D, Russo F, Canfora L, Malusà E, Tartanus M, Furmanczyk EM, et al. (2021) A Genomic and Transcriptomic Study on the DDT-Resistant Trichoderma hamatum FBL 587: First Genetic Data into Mycoremediation Strategies for DDT-Polluted Sites. Microorganisms 9(8):1680. https://doi.org/10.3390/microorganisms9081680 PMID 34442757.
253. Yi F, Liu Y, Hu H, Ding M, Druzhinina IS, Cai FM. (2026) De novo chromosome-scale genome assembly of two mycoparasitic hypocreaceous fungi (Hypocreaceae, Ascomycota). Sci Data 13(1):1660. https://doi.org/10.1038/s41597-026-08051-z PMID 43058189.
254. Feau N, Tanney JB, Herath P, Leal I, Hamelin RC. (2024) Genome sequences of three genetic lineages of the fungus Nothophaeocryptopus gaeumannii, the causal agent of Swiss needle cast on Douglas-fir trees. Microbiol Resour Announc 13(2):e0100823. https://doi.org/10.1128/mra.01008-23 PMID 38265221.
255. Chen C, Keunecke H, Bemm F, Gyetvai G, Neu E, Kopisch-Obuch FJ, et al. (2024) GWAS reveals a rapidly evolving candidate avirulence effector in the Cercospora leaf spot pathogen. Mol Plant Pathol 25(1):e13407. https://doi.org/10.1111/mpp.13407 PMID 38009399.
256. Ogiso-Tanaka E, Itagaki H, Ohmae M, Hosoya T, Hosaka K. (2022) De Novo Genome Assembly of Stinkhorn Mushroom Clathrus columnatus (Basidiomycota, Fungi) Using Illumina and Nanopore Sequencing Data. Microbiol Resour Announc 11(2):e0102621. https://doi.org/10.1128/mra.01026-21 PMID 35142541.
257. Dhakal U, Kim HS, Toomajian C. (2024) The landscape and predicted roles of structural variants in Fusarium graminearum genomes. G3 (Bethesda) 14(6):jkae065. https://doi.org/10.1093/g3journal/jkae065 PMID 38546739.
258. Yang M, Xu M, Chen W, Zhang H, Cheng X, Liu T. (2026) Chromosome-level genome assemblies of the pink snow mold pathogens Microdochium majus and Microdochium nivale. Sci Data 13(1):636. https://doi.org/10.1038/s41597-026-07013-9 PMID 41807424.
259. Grossman NT, Fan Y, Zimin AV, Wear MP, Jedlicka A, Dziedzic A, et al. (2025) Three annotated chromosome-level de novo genome assemblies of Lomentospora prolificans provide evidence for a chromosomal translocation event. G3 (Bethesda) 15(6):jkaf091. https://doi.org/10.1093/g3journal/jkaf091 PMID 40273388.
260. Futagami T, Mori K, Yamashita A, Wada S, Kajiwara Y, Takashita H, et al. (2011) Genome sequence of the white koji mold Aspergillus kawachii IFO 4308, used for brewing the Japanese distilled spirit shochu. Eukaryot Cell 10(11):1586-1587. https://doi.org/10.1128/ec.05224-11 PMID 22045919.
261. Shaw PL, Slippers B, Wingfield BD, Laurent B, Penaud B, Wingfield MJ, et al. (2025) Chromosome-level genome assemblies for the latent pine pathogen, Diplodia sapinea, reveal two accessory chromosomes with distinct genomic features and evolutionary dynamics. G3 (Bethesda) 15(12):jkaf239. https://doi.org/10.1093/g3journal/jkaf239 PMID 41055128.
262. Mead OL, Gueidan C. (2020) Complete Genome Sequence of an Australian Strain of the Lichen-Forming Fungus Endocarpon pusillum (Hedwig). Microbiol Resour Announc 9(50):e01079-20. https://doi.org/10.1128/mra.01079-20 PMID 33303659.
263. Saud Z, Kortsinoglou AM, Kouvelis VN, Butt TM. (2021) Telomere length de novo assembly of all 7 chromosomes and mitogenome sequencing of the model entomopathogenic fungus, Metarhizium brunneum, by means of a novel assembly pipeline. BMC Genomics 22(1):87. https://doi.org/10.1186/s12864-021-07390-y PMID 33509090.
264. Villamizar LF, Barrera G, Hurst M, Glare TR. (2021) Characterization of a new strain of Metarhizium novozealandicum with potential to be developed as a biopesticide. Mycology 12(4):261-278. https://doi.org/10.1080/21501203.2021.1935359 PMID 34900381.
265. Lozano-Tovar MD, Ballestas Álvarez KL, Sandoval-Lozano LA, Palma Mendez GM, Barrera-Cubillos GP. (2023) Study on the insecticidal activity of entomopathogenic fungi for the control of the fruit fly (Anastrepha obliqua), the main pest in mango crop in Colombia. Arch Microbiol 205(3):83. https://doi.org/10.1007/s00203-023-03405-2 PMID 36746793.
266. Parker DM, Wilson AM, Nogueira C, Nielsen KN, Posada SM, Hansen LH, et al. (2026) Genome compartmentalization in a fungal insect pathogen reveals a second mating-type locus on an accessory chromosome. Mol Biol Evol 43(11):msag272. https://doi.org/10.1093/molbev/msag272 PMID 42961953.
267. Wallis CM, Chen J. (2025) Complete mitochondrial genomes of biological control stains in the Trichoderma harzianum Rifai complex (strains DL1-3, KC1-1, and PAR10) isolated from Californian grapevines. Mitochondrial DNA B Resour 10(10):893-898. https://doi.org/10.1080/23802359.2025.2552822 PMID 40909383.
268. Chacón-Vargas K, McCarthy CO, Choi D, Wang L, Yu JH, Gibbons JG. (2021) Comparison of Two Aspergillus oryzae Genomes From Different Clades Reveals Independent Evolution of Alpha-Amylase Duplication, Variation in Secondary Metabolism Genes, and Differences in Primary Metabolism. Front Microbiol 12:691296. https://doi.org/10.3389/fmicb.2021.691296 PMID 34326825.
269. Quenu M, Treindl AD, Lee K, Takemoto D, Thünen T, Ashrafi S, et al. (2022) Telomere-to-Telomere Genome Sequences across a Single Genus Reveal Highly Variable Chromosome Rearrangement Rates but Absolute Stasis of Chromosome Number. J Fungi (Basel) 8(7):670. https://doi.org/10.3390/jof8070670 PMID 35887427.
270. Miller DR, Jacobs JT, Rockefeller A, Singer H, Bollinger IM, Conway J, et al. (2024) Cultivation, chemistry, and genome of Psilocybe zapotecorum. J Psychedelic Stud 8(1):63-81. https://doi.org/10.1556/2054.2023.00332 PMID 41836496.
271. Bollinger IM, Singer H, Jacobs J, Tyler M, Scott K, Pauli CS, et al. (2025) High-quality draft genomes of ecologically and geographically diverse Psilocybe species. Microbiol Resour Announc 14(2):e0025024. https://doi.org/10.1128/mra.00250-24 PMID 39727395.
272. Legan AW, Mack BM, Mehl HL, Wissotski M, Ching'anda C, Maxwell LA, et al. (2023) Complete genome of the toxic mold Aspergillus pseudotamarii isolate NRRL 25517 reveals genomic instability of the aflatoxin biosynthesis cluster. G3 (Bethesda) 13(9):jkad150. https://doi.org/10.1093/g3journal/jkad150 PMID 37401423.
273. Schamann A, Geisen R, Schmidt-Heydt M. (2023) Whole-genome sequence of an Aspergillus parasiticus strain isolated from Kenyan soil. Microbiol Resour Announc 12(9):e0020323. https://doi.org/10.1128/mra.00203-23 PMID 37462395.
274. Yoshioka I, Fahal AH, Kaneko S, Cao W, Yaguchi T. (2025) Itraconazole resistance in Madurella fahalii linked to a distinct homolog of the gene encoding cytochrome P450 14-α sterol demethylase (CYP51). PLoS Negl Trop Dis 19(3):e0012623. https://doi.org/10.1371/journal.pntd.0012623 PMID 40146733.
275. Wang Y, Chen L, Fang W, Zeng Z, Wu Z, Liu F, et al. (2024) Genomic and Comparative Transcriptomic Analyses Reveal Key Genes Associated with the Biosynthesis Regulation of Okaramine B in Penicillium daleae NBP-49626. Int J Mol Sci 25(4):1965. https://doi.org/10.3390/ijms25041965 PMID 38396642.
276. Wang C, Milgate AW, Solomon PS, McDonald MC. (2021) The identification of a transposon affecting the asexual reproduction of the wheat pathogen Zymoseptoria tritici. Mol Plant Pathol 22(7):800-816. https://doi.org/10.1111/mpp.13064 PMID 33949756.
277. McDonald MC, McGinness L, Hane JK, Williams AH, Milgate A, Solomon PS. (2016) Utilizing Gene Tree Variation to Identify Candidate Effector Genes in Zymoseptoria tritici. G3 (Bethesda) 6(4):779-791. https://doi.org/10.1534/g3.115.025197 PMID 26837952.
278. Wu B, Macielog AI, Hao W. (2017) Origin and Spread of Spliceosomal Introns: Insights from the Fungal Clade Zymoseptoria. Genome Biol Evol 9(10):2658-2667. https://doi.org/10.1093/gbe/evx211 PMID 29048531.
279. Chen S-N, Chang Y-C, Yang M-F, Chang C-S, Chen S. (2026) Draft genome sequence of Hericium erinaceus strain BCRC 35669. Microbiol Resour Announc 15(11):e0053626. https://doi.org/10.1128/mra.00536-26 PMID 42841627.
280. Pourmoghaddam MJ, Lambert C, Surup F, Khodaparast SA, Krisai-Greilhuber I, Voglmayr H, et al. (2020) Discovery of a new species of the Hypoxylon rubiginosum complex from Iran and antagonistic activities of Hypoxylon spp. against the Ash Dieback pathogen, Hymenoscyphus fraxineus, in dual culture. MycoKeys 66:105-133. https://doi.org/10.3897/mycokeys.66.50946 PMID 32377154.
281. Lu X, Gong G, Zhang Q, Yang S, Wu H, Zhao M, et al. (2024) Metagenomic analysis reveals high diversity of gut viromes in yaks (Bos grunniens) from the Qinghai-Tibet Plateau. Commun Biol 7(1):1097. https://doi.org/10.1038/s42003-024-06798-y PMID 39242698.
282. Morrison EW, Duong TA, Garnas JR. (2024) A high-quality draft genome sequence of Neonectria faginata, causative agent of beech bark disease of Fagus grandifolia. Microbiol Resour Announc 13(2):e0104823. https://doi.org/10.1128/mra.01048-23 PMID 38265219.
283. Habig M, Grasse AV, Müller J, Stukenbrock EH, Leitner H, Cremer S. (2024) Frequent horizontal chromosome transfer between asexual fungal insect pathogens. Proc Natl Acad Sci U S A 121(11):e2316284121. https://doi.org/10.1073/pnas.2316284121 PMID 38442176.
284. Habig M, Grasse AV, Müller J, Stukenbrock EH, Leitner H, Cremer S. (2023) Frequent horizontal chromosome transfer between asexual fungal insect pathogens. bioRxiv. https://doi.org/10.1101/2023.09.18.558174 Preprint.
285. Montgomery ST, Rezaee H, Sbaraini N, Iszatt J, Mantjani L, Kidd SE, et al. (2026) Draft genome sequences of the pathogenic fungi Scedosporium aurantiacum and Scedosporium apiospermum from clinical isolates. Microbiol Resour Announc 15(1):e0089625. https://doi.org/10.1128/mra.00896-25 PMID 41406070.
286. de Abreu CG, Roesch LFW, Andreote FD, Silva SR, de Moraes TSJ, Zied DC, et al. (2023) Decoding the chromosome-scale genome of the nutrient-rich Agaricus subrufescens: a resource for fungal biology and biotechnology. Res Microbiol 174(8):104116. https://doi.org/10.1016/j.resmic.2023.104116 PMID 37573924.
287. Nappo A, Salamone M, Masi M, Morelli M, Annunziata M, Sonnessa M, et al. (2025) Biotechnological Potential of a Novel Strain of Fusarium proliferatum, a Terrestrial Fungus Adapted to Marine Environment. Environ Microbiol Rep 17(4):e70143. https://doi.org/10.1111/1758-2229.70143 PMID 40611708.
288. Hiltunen M, Ament-Velásquez SL, Ryberg M, Johannesson H. (2022) Stage-specific transposon activity in the life cycle of the fairy-ring mushroom Marasmius oreades. Proc Natl Acad Sci U S A 119(46):e2208575119. https://doi.org/10.1073/pnas.2208575119 PMID 36343254.
289. Barragan AC, Latorre SM, Mock PG, Harant A, Win J, Malmgren A, et al. (2022) Wild grass isolates of  Magnaporthe  (Syn.  Pyricularia  ) spp. from Germany can cause blast disease on cereal crops. bioRxiv. https://doi.org/10.1101/2022.08.29.505667 Preprint.
290. Jin H, Yu J, Kaleku J, Lee Y, Park E, Lee H, et al. (2023) High-Quality Genome Resource of a Novel Venturiaceae sp. KMAF11, Isolated from Diseased Colobanthus quitensis, an Antarctic Flowering Plant. Plant Dis 107(3):911-914. https://doi.org/10.1094/pdis-03-22-0706-a PMID 36265155.
291. Kim W, Lichtenzveig J, Syme RA, Williams AH, Peever TL, Chen W. (2019) Identification of a Polyketide Synthase Gene Responsible for Ascochitine Biosynthesis in Ascochyta fabae and Its Abrogation in Sister Taxa. mSphere 4(5):e00622-19. https://doi.org/10.1128/msphere.00622-19 PMID 31554725.
292. Degradi L, Tava V, Kunova A, Cortesi P, Saracchi M, Pasquali M. (2021) Telomere to Telomere Genome Assembly of Fusarium musae F31, Causal Agent of Crown Rot Disease of Banana. Mol Plant Microbe Interact 34(12):1455-1457. https://doi.org/10.1094/mpmi-05-21-0127-a PMID 34388352.
293. Sir EB, Becker K, Lambert C, Bills GF, Kuhnert E. (2019) Observations on Texas hypoxylons, including two new Hypoxylon species and widespread environmental isolates of the H. croceum complex identified by a polyphasic approach. Mycologia 111(5):832-856. https://doi.org/10.1080/00275514.2019.1637705 PMID 31460851.
294. Moore LC, Brenneman TB, Waliullah S, Bock CH, Ali ME. (2022) Multiple Mutations and Overexpression in the CYP51A and B Genes Lead to Decreased Sensitivity of Venturia effusa to Tebuconazole. Curr Issues Mol Biol 44(2):670-685. https://doi.org/10.3390/cimb44020047 PMID 35723332.
295. Witte TE, Harris LJ, Nguyen HDT, Hermans A, Johnston A, Sproule A, et al. (2021) Apicidin biosynthesis is linked to accessory chromosomes in Fusarium poae isolates. BMC Genomics 22(1):591. https://doi.org/10.1186/s12864-021-07617-y PMID 34348672.
296. Sandell L, Forsythe A, Mirandola A, Jorayev S, Urquhart AS, Granger Farbos A, et al. (2025) The role of toxin/antidote genes in the maintenance and evolution of accessory chromosomes in Fusarium. Genetics 231(4):iyaf197. https://doi.org/10.1093/genetics/iyaf197 PMID 40973630.
297. Awan AR, Winter JM, Turner D, Shaw WM, Suz LM, Bradshaw AJ, et al. (2018) Convergent evolution of psilocybin biosynthesis by psychedelic mushrooms. bioRxiv. https://doi.org/10.1101/374199 Preprint.
298. Guo M, Ma X, Zhou Y, Bian Y, Liu G, Cai Y, et al. (2023) Genome Sequencing Highlights the Plant Cell Wall Degrading Capacity of Edible Mushroom Stropharia rugosoannulata. J Microbiol 61(1):83-93. https://doi.org/10.1007/s12275-022-00003-7 PMID 36723791.
299. Xia B, Chen J, Ma B, Dai X, Kong Z. (2026) Whole-Genome Resequencing Reveals Genetic Variation and Selection Signals in Fusarium acuminatum Causing Astragalus Root Rot. J Fungi (Basel) 12(7):476. https://doi.org/10.3390/jof12070476 PMID 42506238.
300. Gluck-Thaler E, Ralston T, Konkel Z, Ocampos CG, Ganeshan VD, Dorrance AE, et al. (2022) Giant Starship Elements Mobilize Accessory Genes in Fungal Genomes. Mol Biol Evol 39(5):msac109. https://doi.org/10.1093/molbev/msac109 PMID 35588244.
301. Cedeño-Sanchez M, Charria-Girón E, Lambert C, Luangsa-Ard JJ, Decock C, Franke R, et al. (2023) ﻿Segregation of the genus Parahypoxylon (Hypoxylaceae, Xylariales) from Hypoxylon by a polyphasic taxonomic approach. MycoKeys 95:131-162. https://doi.org/10.3897/mycokeys.95.98125 PMID 37251992.
302. Duong TA, Aylward J, Ametrano CG, Poudel B, Santana QC, Wilken PM, et al. (2021) IMA Genome - F15 : Draft genome assembly of Fusarium pilosicola, Meredithiella fracta, Niebla homalea, Pyrenophora teres hybrid WAC10721, and Teratosphaeria viscida. IMA Fungus 12(1):30. https://doi.org/10.1186/s43008-021-00077-9 PMID 34645521.
303. Cho SE, Kwag YN, Han SK, Lee DH, Kim CS. (2022) Complete mitochondrial genome sequence of Pulveroboletus ravenelii (Boletales, Basidiomycota). Mitochondrial DNA B Resour 7(9):1581-1582. https://doi.org/10.1080/23802359.2022.2110006 PMID 36082043.
304. Li X, Wang X, Li L, Lei R. (2024) Whole-genome sequence and annotation of Diaporthe australafricana strain CBS 118571. Microbiol Resour Announc 13(10):e0051524. https://doi.org/10.1128/mra.00515-24 PMID 39212354.
305. Gao C, Liu X, Zhao B, Feng H, Huang L. (2026) High-Quality Genome Assembly of Diplocarpon coronariae Unveils LTR Retrotransposon-Driven Structural Dynamics in Fungi Evolution. Mol Ecol Resour 26(1):e70070. https://doi.org/10.1111/1755-0998.70070 PMID 41174887.
306. Wang C, Xiao D, Dun B, Yin M, Tsega AS, Xie L, et al. (2022) Chemometrics and genome mining reveal an unprecedented family of sugar acid-containing fungal nonribosomal cyclodepsipeptides. Proc Natl Acad Sci U S A 119(32):e2123379119. https://doi.org/10.1073/pnas.2123379119 PMID 35914151.
307. Gu Q, Chu S, Huang Q, Li L, Chen A, Hsiang T, et al. (2024) Genome sequences of Colletotrichum eleusines and C. echinochloae: two pathogens from Poaceae weeds. Microbiol Resour Announc 13(3):e0072223. https://doi.org/10.1128/mra.00722-23 PMID 38329356.
308. Sigova EA, Dvorianinova EM, Rozhmina TA, Kudryavtseva LP, Zhernova DA, Kaplun AM, et al. (2024) Complete Annotated Genome Assembly of Flax Pathogen Colletotrichum lini. J Fungi (Basel) 10(9):605. https://doi.org/10.3390/jof10090605 PMID 39330365.
309. Dvorianinova EM, Sigova EA, Mollaev TD, Rozhmina TA, Kudryavtseva LP, Novakovskiy RO, et al. (2023) Comparative Genomic Analysis of Colletotrichum lini Strains with Different Virulence on Flax. J Fungi (Basel) 10(1):32. https://doi.org/10.3390/jof10010032 PMID 38248942.
310. Sigova EA, Pushkova EN, Rozhmina TA, Kudryavtseva LP, Zhuchenko AA, Novakovskiy RO, et al. (2023) Assembling Quality Genomes of Flax Fungal Pathogens from Oxford Nanopore Technologies Data. J Fungi (Basel) 9(3):301. https://doi.org/10.3390/jof9030301 PMID 36983469.
311. Sigova EA, Dvorianinova EM, Arkhipov AA, Rozhmina TA, Kudryavtseva LP, Kaplun AM, et al. (2024) Nanopore Data-Driven T2T Genome Assemblies of Colletotrichum lini Strains. J Fungi (Basel) 10(12):874. https://doi.org/10.3390/jof10120874 PMID 39728370.
312. Wang L, Jia R, Hao J, Chen Z, Zhang X, Wang N, et al. (2025) Scaffold-level genome assembly of Fusarium neocosmosporiellum strain CA18-1. Sci Data 12(1):762. https://doi.org/10.1038/s41597-025-05073-x PMID 40341731.
313. Yulfo-Soto GE, Baruah IK, Amoako-Attah I, Bukari Y, Meinhardt LW, Bailey BA, et al. (2024) Draft hybrid genome sequence of phytopathogen Marasmius tenuissimus strain MS-2, isolated from cacao in Ghana. Microbiol Resour Announc 13(10):e0071424. https://doi.org/10.1128/mra.00714-24 PMID 39212352.
314. Wang X, Lei R, Li X, Li L, Wang X. (2025) Complete genome sequence of Diaporthe vaccinii Shear, a fungal isolated from blueberry. Microbiol Resour Announc 14(10):e0000125. https://doi.org/10.1128/mra.00001-25 PMID 40862361.
315. He X, Yuan Z. (2021) Near-Chromosome-Level Genome Assembly of the Dark Septate Endophyte Laburnicola rhizohalophila: A Model for Investigating Root-Fungus Symbiosis. Genome Biol Evol 13(3):evab026. https://doi.org/10.1093/gbe/evab026 PMID 33570561.
316. Yuan Z, Druzhinina IS, Gibbons JG, Zhong Z, Van de Peer Y, Rodriguez RJ, et al. (2021) Divergence of a genomic island leads to the evolution of melanization in a halophyte root fungus. ISME J 15(12):3468-3479. https://doi.org/10.1038/s41396-021-01023-8 PMID 34108667.
317. Li Z, Zhu Z, Qian K, Tang B, Han B, Zhong Z, et al. (2024) Intraspecific diploidization of a halophyte root fungus drives heterosis. Nat Commun 15(1):5872. https://doi.org/10.1038/s41467-024-49468-7 PMID 38997287.
318. Cho SE, Jo JW, Kwag YN, Lee H, Chung JW, Oh SH, et al. (2021) Complete mitochondrial genome sequence of Gymnopilus junonius. Mitochondrial DNA B Resour 6(3):1020-1021. https://doi.org/10.1080/23802359.2021.1895692 PMID 33796724.
319. Zhang SD, Chen LL, Li CY, Long XQ, Yang X, He XD, et al. (2025) Optimization of cultural conditions for pectinase production by Diaporthe isolate Z1-1N and its pathogenicity on kiwifruit. PeerJ 13:e19207. https://doi.org/10.7717/peerj.19207 PMID 40256738.
320. Wang Y, Xu WT, Lu RS, Chen M, Liu J, Sun XQ, et al. (2023) Genome Sequence Resource for Colletotrichum gloeosporioides, an Important Pathogenic Fungus Causing Anthracnose of Dioscorea alata. Plant Dis 107(3):893-895. https://doi.org/10.1094/pdis-03-22-0567-a PMID 36265140.
321. Harrigian F, LeBlanc N, Eriksen RL, Bush E, Salamanca LR, Salgado-Salazar C. (2025) Uncovering the Fungus Responsible for Stem and Root Rot of False Indigo: Pathogen Identification, New Disease Description, and Genome Analyses. Plant Dis 109(4):921-930. https://doi.org/10.1094/pdis-07-24-1396-re PMID 39504142.
322. Duan H, Jones AW, Hewitt T, Mackenzie A, Hu Y, Sharp A, et al. (2022) Physical separation of haplotypes in dikaryons allows benchmarking of phasing accuracy in Nanopore and HiFi assemblies with Hi-C data. Genome Biol 23(1):84. https://doi.org/10.1186/s13059-022-02658-2 PMID 35337367.
323. Zhang Z, Fedarko MW, Bankevich A, Pevzner PA. (2026) MGA: a tool for haplotype-mixed assembly of long and accurate reads. Genome Biol 27(1):201. https://doi.org/10.1186/s13059-026-04128-5 PMID 42310681.
324. Sperschneider J, Hewitt T, Lewis DC, Periyannan S, Milgate AW, Hickey LT, et al. (2023) Nuclear exchange generates population diversity in the wheat leaf rust pathogen Puccinia triticina. Nat Microbiol 8(11):2130-2141. https://doi.org/10.1038/s41564-023-01494-9 PMID 37884814.
325. Salcedo A, Rutter W, Wang S, Akhunova A, Bolus S, Chao S, et al. (2017) Variation in the AvrSr35 gene determines Sr35 resistance against wheat stem rust race Ug99. Science 358(6370):1604-1606. https://doi.org/10.1126/science.aao7294 PMID 29269474.
326. Guo Y, Betzen B, Salcedo A, He F, Bowden RL, Fellers JP, et al. (2022) Population genomics of Puccinia graminis f.sp. tritici highlights the role of admixture in the origin of virulent wheat rust races. Nat Commun 13(1):6287. https://doi.org/10.1038/s41467-022-34050-w PMID 36271077.
327. Wang X, Zein WM, D'Souza L, Roberson C, Wetherby K, He H, et al. (2017) Applying next generation sequencing with microdroplet PCR to determine the disease-causing mutations in retinal dystrophies. BMC Ophthalmol 17(1):157. https://doi.org/10.1186/s12886-017-0549-5 PMID 28838317.
328. Yildirir G, Sperschneider J, Malar C M, Chen ECH, Iwasaki W, Cornell C, et al. (2022) Long reads and Hi-C sequencing illuminate the two-compartment genome of the model arbuscular mycorrhizal symbiont Rhizophagus irregularis. New Phytol 233(3):1097-1107. https://doi.org/10.1111/nph.17842 PMID 34747029.
329. Masclaux FG, Wyss T, Pagni M, Rosikiewicz P, Sanders IR. (2019) Investigating unexplained genetic variation and its expression in the arbuscular mycorrhizal fungus Rhizophagus irregularis: A comparison of whole genome and RAD sequencing data. PLoS One 14(12):e0226497. https://doi.org/10.1371/journal.pone.0226497 PMID 31881076.
330. Spanner R, Nazareno ES, Henningsen EC, Feist A, Matny O, Moscou MJ, et al. (2026) Haplotype-phased genomes of the barley leaf rust pathogen reveal evidence of repeat element expansion and somatic hybridization. G3 (Bethesda) 16(8):jkag137. https://doi.org/10.1093/g3journal/jkag137 PMID 42210017.
331. Spanner R, Nazareno ES, Henningsen EC, Feist A, Moscou MJ, Rouse MN, et al. (2026) Haplotype-phased genomes of the barley leaf rust pathogen reveal evidence of repeat element expansion and somatic hybridization. bioRxiv. https://doi.org/10.64898/2026.01.30.702850 Preprint.
332. Zaccaron AZ, Søndreli KL, LeBoldus JM, Weisberg AJ. (2026) Chromosome-scale nuclear and mitochondrial genome assemblies reveal extreme genome compartmentalization in the hazelnut pathogen  Anisogramma anomala. bioRxiv. https://doi.org/10.64898/2026.10.20.760510 Preprint.
333. Wang Z, Du Y, Li S, Xu X, Chen X. (2023) A Complete Genome Sequence of Podosphaera xanthii Isolate YZU573, the Causal Agent of Powdery Mildew Isolated from Cucumber in China. Pathogens 12(4):561. https://doi.org/10.3390/pathogens12040561 PMID 37111452.
334. Cissé OH, Ma L, Dekker JP, Khil PP, Youn JH, Brenchley JM, et al. (2021) Genomic insights into the host specific adaptation of the Pneumocystis genus. Commun Biol 4(1):305. https://doi.org/10.1038/s42003-021-01799-7 PMID 33686174.
335. Xiong X, Geden CJ, Tan Y, Zhang Y, Zhang D, Werren JH, et al. (2024) Genome Structure, Evolution, and Host Shift of Nosema. Biology (Basel) 13(11):952. https://doi.org/10.3390/biology13110952 PMID 39596907.
336. Webster VL, Hemmings S, Pérez M, Fisher MC, Brown MJF, Farrer RA. (2024) Revealing the genome of the microsporidian Vairimorpha bombi, a potential driver of bumble bee declines in North America. G3 (Bethesda) 14(4):jkae029. https://doi.org/10.1093/g3journal/jkae029 PMID 38334143.
337. Angst P, Ebert D, Fields PD. (2025) Variation in Genome Architecture and Epigenetic Modification Across the Microsporidia Phylogeny. Genome Biol Evol 17(9):evaf166. https://doi.org/10.1093/gbe/evaf166 PMID 40857611.
338. Angst P, Ebert D, Fields PD. (2025) Variation in genome architecture and epigenetic modification across the microsporidia phylogeny. bioRxiv. https://doi.org/10.1101/2025.01.20.633886 Preprint.
339. Duan L, Zheng Y, Zhou Q, Zhou Y, Yan M, Liu Y, et al. (2026) Comparative Genomic Analysis Reveals Evolutionary Features of Glugea plecoglossi, a Fish-Infecting Microsporidian Parasite of Ayu (Plecoglossus altivelis). Biology (Basel) 15(20):1848. https://doi.org/10.3390/biology15201848 PMID 42939450.
340. Stajich JE, Lovett B, Ettinger CL, Carter-House DA, Kurbessoian T, Kasson MT. (2022) An Improved 1.5-Gigabase Draft Assembly of Massospora cicadina (Zoopagomycota), an Obligate Fungal Parasite of 13- and 17-Year Cicadas. Microbiol Resour Announc 11(10):e0036722. https://doi.org/10.1128/mra.00367-22 PMID 36036589.
341. Ettinger CL, Lovett B, Kasson MT, Stajich JE. (2022) Metagenome-Assembled Genomes of Bacteria Associated with Massospora cicadina Fungal Plugs from Infected Brood VIII Periodical Cicadas. Microbiol Resour Announc 11(10):e0041322. https://doi.org/10.1128/mra.00413-22 PMID 36036588.
