# Tips, Tricks and Troubleshooting

## Working with data

### The IEG tool

There is a tool available that can read IEG files and give information especially related to REMO data. The tool is available here:

    http://git.gerics.de/REMO/ieg.git

The ieg tool is a simple command line interface tool to quickly read IEG files. It also supports non-standard IEG files with more than 50 levels (e.g., for g-files).\
To install the tool, go to the build directory and adapt Makefile.h for your system. To use one of the default headers, just copy it over Makefile.h.

Then just try:

    make

and afterwards:

    make install

The final installation process will copy the executable to your personal `$HOME/bin` directory. To use ieg, the `$HOME/bin` should be in your `PATH` environment variable.

You can then use the command, e.g., using the `info` option to get REMO related information about the file. The program contains a REMO table to get some meta information about codes in an IEG file.

    ieg info file

### PyRemo and PyPlot Tools

A python library that can handel some REMO data manipulation is available here:

    http://git.gerics.de/PyREMO/PyREMO.git

You can download it and add it to your `PYTHONPATH` environment variable to import it to your own scripts for using it. On MISTRAL, it is available from the GERICS project:

    export PYTHONPATH=/work/ch0636/software/python/PyRemo-1.0.0:\${PYTHONPATH}

The PyPlot library contains tools for plotting REMO data and is available here:

    http://git.gerics.de/PyREMO/PyPlotTools.git

Once downloaded, the tools should be added to you `PATH` variable to be available on the command line for use in further scripts. Again, on MISTRAL, it is available by adding this line to your .profile or .bashrrc file:

    export PATH=/work/ch0636/sw/python/PyPlotTools-1.2.0:\$PATH

### Missing Files

If working with forcing data, it might sometimes be the case that some files are missing. E.g., if you apply double-nesting and you create high-resolution forcing data from an earlier low-resolution REMO run, you are probably missing the very first a-file at 0 hours. You can then simply copy the 6 hour forcing file to a 0 hour forcing file and change the date to 0 hours. The same holds for the very last forcing file.

## Some more Tricks...

#### Working with HPSS

On MISTRAL, you have to load the pftp module to use it. You also need to create a .netrc file in your home directory so that a run script can automatically login to the archive. According to the DKRZ page, it should look like this:

    machine tape login <user> password <password>
    machine tape.dkrz.de login <user> password <password>

Remember that this file must not be readable by anyone but the user! So you need to set permissions of this file, using, e.g., `chmod 600`.

#### Working with tar-files

Did you know that you can easily delete and add files from and to a tar-archive? To delete a file from a tar-archive, you can use the command

    tar --append --file=collection.tar rock

or to remove a file, use

    tar --delete --file=collection.tar rock

These commands are very useful when working with tar archives of forcing files of output data.

#### Working with GIT

It seems, that you only can clone a gerics git repository per http on MISTRAL. You also need to disable ssl verification by using the flag “-c http.sslVerify=false” or by adding it to your .gitconfig in your home directory, e.g.:

    [http]
        sslVerify = false

If the flag does not work, you will probably have to load a newer git version with the module command. You can also add your gitlab credentials to your .netrc file in your home directory, e.g.,

    machine git.gerics.de login <user> password <password>

See only the history of your branch, e.g., when it was created

    git log <branch> --not master

## Troubleshooting

#### Endianness

Sometimes REMO might crash when trying to read an IEG file with some error output. This is very often due to a problem with the endianness of the forcing file. As a default, REMO is usually compiled with a convert flag that force REMO to read and write binary files in the Big Endian format. If REMO fails to read a binary file, you should check the endianess of the input file using the `cdo sinfo` command. Then you should check in the Makefile if the compiler options contain some *convert* flag like, e.g., `-convert big_endian` and if it is consistent with the endianness of the input file.

## Naming Conventions[^1]

- a002155aYYYYMM.tar : These files contain the 6-hourly forcing data for REMO (“a” = “Antrieb” = forcing). The individual ieg files in the archive are organised by time and are named a002155aYYYYMMDDHH, one file every 6 hours.
- e002155eYYYYMM.tar: These are the main result files (“e” = “Ergebnis” = result) for the 2D fields, usually in hourly resolution (hourly means). The individual ieg files in this archive are organised by CODES (3- digit code number CCC) and are named e002155e_cCCC_YYYYMM, one file for each code.
- e002155tYYYYMM.tar : These archives contain 6-hourly model results (instantaneous values) for a number 2D surface fields and for the 3D atmospheric fields. The individual ieg files in the archive are organised by time and are named e002155tYYYYMMDDHH, one file every 6 hours. Among other purposes, the t-files are used for computing the forcing for finer-resolution REMO experiments.
- e002155mYYYYMM.tar : These archives contain monthly means (“m”) and monthly standard deviations (“s”) of the most important 2D fields Each archive consists of two individual files: e002155mYYYYMM (monthly means) e002155sYYYYMM (monthly standard deviations).
- e002155fYYYYMM.tar : These archives contain the model restart files, i.e. the prognostic fields at the last two time steps of the month. They are written at the end of each month’s calculation and are read by the model at the beginning of the next month’s calculation for initialisation. Each archive consists of two individual files: e002155fYYYYMM and e002155gYYYYMM (two time steps).

## The IEG Format[^2]

The generic data format used by REMO is a “Max Planck -internal” FORTRAN binary format which is usually referred to as “ieg-format” (ieg). Both the model input data (surface library, forcing fields) and the model output are based on this format. Sometimes, a reduced format called “service-format” (srv) is used which contains the same binary data fields but a reduced header (see below). Both the ieg and the srv format have the following sequential block structure:\
HEADER 1, FIELD 1\
HEADER 2, FIELD 2\
HEADER 3, FIELD 3\
...\
HEADER n, FIELD n\
The header precedes the following binary 2D-field (nx\*ny) and contains information on its basic characteristics (code number, date and time, level, etc.). The header consists of 58 INTEGER and 101 REAL values (ieg format) and 8 INTEGER values (srv format) while the binary field consists of (nx\*ny) REAL values.\
A typical FORTRAN routine that opens an ieg model result file (nx=121, ny=121) and reads in the first header and the first field would look like this:

    PROGRAM READ_IEG
    INTEGER, PARAMETER :: NX = 121, NY = 121
    INTEGER IPDB(37), IGDB(22)
    REAL REF, AK(50), BK(50)
    REAL FIELD(NX,NY)
    OPEN(20,file='infile.ieg', FORM="UNFORMATTED")
    READ(20) IPDB,(IGDB(I),I=1,18),REF,(IGDB(J),J=20,22),AK,BK
    READ(20) FIELD
    CLOSE(20)
    END PROGRAM

For the reduced srv format the program looks more simple:

    PROGRAM READ_SRV
    INTEGER, PARAMETER :: NX = 121, NY = 121
    INTEGER IHEAD(8)
    REAL FIELD(NX,NY)
    OPEN(20,file='infile.srv', FORM="UNFORMATTED")
    READ(20) IHEAD
    READ(20) FIELD
    CLOSE(20)
    END PROGRAM

In the case of ieg, the IPDB header field contains the “Product Definition Block”, the IGDB field the “Grid Definition Block”, and the AK and BK arrays define the vertical grid on which the model results are based (hybrid sigma coordinate system; NLEV+1 pairs for NLEV levels). The real variable REF ist usually set to 0.0. The components of the IPDB and IGDB arrays are listed in Table \[tab:igdb\] and \[tab:ipdb\]

| 1 | Length of the Grid Definition Block in Octets |
|----|----|
| 2 | Number of unused Bits at the end of the GDB |
| 3 | Reserved |
| 4 | Data Representation (10 for rotated Grid) |
| 5 | **Number of grid points in x-direction 6 &**Number of grid points in y-direction 7 & Latitude $\varphi$ of lower left corner in the rotated system in $10^{-3}$ degree 8 & Longitude $\lambda$ of lower left corner in the rotated system in $10^{-3}$ degree 9 & Flag 10 & Latitude $\varphi$ of upper right corner in $10^{-3}$ degree 11 & Longitude $\lambda$ of upper right corner in $10^{-3}$ degree 12 & Latitude increment (resolution) $\Delta\varphi$ in x-direction in $10^{-3}$ degree 13 & Longitude increment (resolution) $\Delta\lambda$ in y-direction in $10^{-3}$ degree 14 & Flag 15 & Scanning Mode 16 & Reserved 17 & Latitude $\varphi$ of rotated south pole in the non-rotated system in $10^{-3}$ degree 18 & Longitude $\lambda$ of rotated south pole in the non-rotated system in $10^{-3}$ degree 19 & Rotation angle saved in REF 20 & Not used 21 & Not used 22 & Not used from 23 on & Vertical Coordinate Parameters saved in AK and BK \*\*\*\* |

Table: IEG Format; Grid Definition Block contained in IGDB, REF, AK and BK.

| 1   | Length of the Product Definition Block in Octets |
|-----|--------------------------------------------------|
| 2   | Edition number                                   |
| 3   | Station ID                                       |
| 4   | Type ID                                          |
| 5   | Catalouge number                                 |
| 6   | Block flag, shows if more blocks are following   |
| 7   | Code Number                                      |
| 8   | Level type                                       |
| 9   | Level type, depends on nr. 8                     |
| 10  | Level height                                     |
| 11  | Year                                             |
| 12  | Month                                            |
| 13  | Day                                              |
| 14  | Hour                                             |
| 15  | Minutes                                          |
| 16  | Time unit                                        |
| 17  | Not used                                         |
| 18  | Not used                                         |
| 19  | 10: Prediction time,                             |
|     | 4: Sum for a prediction time,                    |
|     | 3: mean for a prediction time                    |
| 20  | For mean values                                  |
| 21  | Reserved                                         |
| 22  | Free                                             |

Table: IEG Format; Product Definition Block contained in IPDB.

Within each binary field, the first value represents the lower left grid box, with columns varying faster than lines (i.e., the lowermost line is filled at first from left to right before starting with the second line). Regarding the sequence of the fields, the date and time are the parameters that vary slowest, then the code and then the level. For instance, in a model results file containing two parameters (code 1 and code 2, both defined on 27 levels) for two points in time (date 1 and date 2) the sequence would look like this:\
HEADER date 1, code 1, level 1\
FIELD date 1, code 1, level 1\
HEADER date 1, code 1, level 2\
FIELD date 1, code 1, level 2\
...\
HEADER date 1, code 1, level 27\
FIELD date 1, code 1, level 27\
HEADER date 1, code 2, level 1\
FIELD date 1, code 2, level 1\
HEADER date 1, code 2, level 2\
FIELD date 1, code 2, level 2\
HEADER date 1, code 2, level 27\
FIELD date 1, code 2, level 27\
HEADER date 2, code 1, level 1\
FIELD date 2, code 1, level 1\
HEADER date 2, code 1, level 2\
FIELD date 2, code 1, level 2\
...\
HEADER date 2, code 1, level 27\
FIELD date 2, code 1, level 27\
HEADER date 2, code 2, level 1\
FIELD date 2, code 2, level 1\
HEADER date 2, code 2, level 2\
FIELD date 2, code 2, level 2\
...\
HEADER date 2, code 2, level 27\
FIELD date 2, code 2, level 27\
needs to be translated\
Das IEG-Format ist im IEEE Binärformat abgespeichert, wobei zwei computerabhängige Formatierungen vorliegen, die sich durch die Anordnungen der Bytes unterscheiden, das sogenannte Big-Endian und Little-Endian Format. Alle Daten in der CERA Datenbank liegen im Big-Endian Format vor und können mit FORTRAN Programmen unter UNIX problemlos eingelesen werden. Linux und Windows Computer verwenden das Little-Endian Format. Daher müssen die Daten evt. vorher umformatiert werden, nur dann nicht, wenn der FORTRAN Compiler in der Lage ist auch Big-Endian Formate einzulesen. Die CDOs können mit beiden Datenformaten umgehen, so dass hier keine Konvertiereung notwendig ist.

## Code List of Variables

<table>
<caption>Code List</caption>
<colgroup>
<col style="width: 10%" />
<col style="width: 10%" />
<col style="width: 10%" />
<col style="width: 10%" />
<col style="width: 40%" />
<col style="width: 10%" />
<col style="width: 10%" />
</colgroup>
<thead>
<tr>
<th>code</th>
<th>layers</th>
<th>name</th>
<th>type</th>
<th>description</th>
<th>unit</th>
<th>output</th>
</tr>
</thead>
<tbody>
<tr>
<td>1</td>
<td>1</td>
<td>WS1</td>
<td></td>
<td>soil wetness of layer 1</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>2</td>
<td>1</td>
<td>WS2</td>
<td></td>
<td>soil wetness of layer 2</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>3</td>
<td>1</td>
<td>WS3</td>
<td></td>
<td>soil wetness of layer 3</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>4</td>
<td>1</td>
<td>WS4</td>
<td></td>
<td>soil wetness of layer 4</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>5</td>
<td>1</td>
<td>WS5</td>
<td></td>
<td>soil wetness of layer 5</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>6</td>
<td>1</td>
<td>DZR</td>
<td></td>
<td>Rooting depth</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>7</td>
<td>1</td>
<td>DZS</td>
<td></td>
<td>Soil depth until bedrock derived from textures</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>8</td>
<td>1</td>
<td>FKSAT</td>
<td></td>
<td>Saturated hydraulic conductivity (Clapp and Hornberger)</td>
<td>[m/s]</td>
<td></td>
</tr>
<tr>
<td>9</td>
<td>1</td>
<td>FMPOT</td>
<td></td>
<td>Matrix potential</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>10</td>
<td>1</td>
<td>BCLAPP</td>
<td></td>
<td>Exponent b in Clapp and Hornberger</td>
<td></td>
<td></td>
</tr>
<tr>
<td>11</td>
<td>1</td>
<td>VPOR</td>
<td></td>
<td>Volumetric soil porosity</td>
<td>[m/m]</td>
<td></td>
</tr>
<tr>
<td>12</td>
<td>1</td>
<td>ETRANS</td>
<td></td>
<td>Transpiration at the surface</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>13</td>
<td>1</td>
<td>EBSOIL</td>
<td></td>
<td>Bare soil evaporation at the surface</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>14</td>
<td>nl-1</td>
<td>FTKVM</td>
<td></td>
<td>turbulent transfer coefficient of momentum in the atmosphere</td>
<td></td>
<td></td>
</tr>
<tr>
<td>15</td>
<td>nl-1</td>
<td>FTKVH</td>
<td></td>
<td>turbulent transfer coefficient of heat in the atmosphere</td>
<td></td>
<td></td>
</tr>
<tr>
<td>16</td>
<td></td>
<td>TGLAC1</td>
<td></td>
<td>GLACIER: Temperature of upper ice layer</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>17</td>
<td></td>
<td>TGLAC2</td>
<td></td>
<td>GLACIER: Temperature of lower ice layer</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>18</td>
<td></td>
<td>GLD</td>
<td></td>
<td>GLACIER: Ice thickness</td>
<td>[m w.e.]</td>
<td></td>
</tr>
<tr>
<td>19</td>
<td></td>
<td>GLRUN</td>
<td></td>
<td>GLACIER: Surface runoff originating runoff from glaciated fraction (reference area: total land area)</td>
<td>[mm]</td>
<td></td>
</tr>
<tr>
<td>20</td>
<td></td>
<td>GLDRAIN</td>
<td></td>
<td>GLACIER: Drainage originating from glaciated fraction (reference area: total land area)</td>
<td>[mm]</td>
<td></td>
</tr>
<tr>
<td>21</td>
<td></td>
<td>GLACIER</td>
<td></td>
<td>GLACIER: Fractional glacier cover</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>22</td>
<td></td>
<td>TD3G</td>
<td></td>
<td>GLACIER: Soil temperature of glaciated fraction (1st layer)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>23</td>
<td></td>
<td>TD4G</td>
<td></td>
<td>GLACIER: Soil temperature of glaciated fraction (2nd layer)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>24</td>
<td></td>
<td>TD5G</td>
<td></td>
<td>GLACIER: Soil temperature of glaciated fraction (3rd layer)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>25</td>
<td></td>
<td>TDG</td>
<td></td>
<td>GLACIER: Soil temperature of glaciated fraction (4th layer)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>26</td>
<td></td>
<td>TDCLG</td>
<td></td>
<td>GLACIER: Soil temperature of glaciated fraction (5th layer)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>27</td>
<td></td>
<td>WI3G</td>
<td></td>
<td>GLACIER: Fraction of frozen soil of glaciated fraction (1st layer)</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>28</td>
<td></td>
<td>WI4G</td>
<td></td>
<td>GLACIER: Fraction of frozen soil of glaciated fraction (2nd layer)</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>29</td>
<td></td>
<td>WI5G</td>
<td></td>
<td>GLACIER: Fraction of frozen soil of glaciated fraction (3rd layer)</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>30</td>
<td></td>
<td>WIG</td>
<td></td>
<td>GLACIER: Fraction of frozen soil of glaciated fraction (4th layer)</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>31</td>
<td></td>
<td>WICLG</td>
<td></td>
<td>GLACIER: Fraction of frozen soil of glaciated fraction (5th layer)</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>32</td>
<td></td>
<td>GLACCI</td>
<td></td>
<td>GLACIER: Ice accumulation on glaciated fraction (reference area: glaciated area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>33</td>
<td></td>
<td>GLABLI</td>
<td></td>
<td>GLACIER: Ice ablation on glaciated fraction (reference area: glaciated area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>34</td>
<td></td>
<td>GLACCS</td>
<td></td>
<td>GLACIER: Snow accumulation on glaciated fraction (reference area: glaciated area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>35</td>
<td></td>
<td>GLABLS</td>
<td></td>
<td>GLACIER: Snow ablation on glaciated fraction (reference area: glaciated area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>36</td>
<td></td>
<td>GLVOL</td>
<td></td>
<td>GLACIER: Ice volume</td>
<td>[m³ w.e.]</td>
<td></td>
</tr>
<tr>
<td>37</td>
<td></td>
<td>SRADSGI</td>
<td></td>
<td>GLACIER: Surface incoming solar radiation on glaciated fraction</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>38</td>
<td></td>
<td>SRADSGO</td>
<td></td>
<td>GLACIER: Surface outgoing solar radiation on glaciated fraction</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>49</td>
<td>1</td>
<td>TRSOL</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>51</td>
<td>1</td>
<td>EMTEF</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>52</td>
<td>1</td>
<td>TRSOF</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>53</td>
<td>1</td>
<td>DRAIN</td>
<td>s</td>
<td>drainage (part of 160)</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>54</td>
<td>1</td>
<td>TSL</td>
<td></td>
<td>surface temperature (land)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>55</td>
<td>1</td>
<td>TSW</td>
<td></td>
<td>surface temperature (water)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>56</td>
<td>1</td>
<td>TSI</td>
<td></td>
<td>surface temperature (ice)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>57</td>
<td>1</td>
<td>USTRL</td>
<td>m</td>
<td>surface u-stress (land)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>58</td>
<td>1</td>
<td>USTRW</td>
<td>m</td>
<td>surface u-stress (water)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>59</td>
<td>1</td>
<td>USTRI</td>
<td>m</td>
<td>surface u-stress (ice)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>60</td>
<td>1</td>
<td>VSTRL</td>
<td>m</td>
<td>surface v-stress (land)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>61</td>
<td>1</td>
<td>VSTRW</td>
<td>m</td>
<td>surface v-stress (water)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>62</td>
<td>1</td>
<td>VSTRI</td>
<td>m</td>
<td>surface v-stress (ice)</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>63</td>
<td>1</td>
<td>EVAPL</td>
<td>s</td>
<td>surface evaporation (land)</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>64</td>
<td>1</td>
<td>EVAPW</td>
<td>s</td>
<td>surface evaporation (water)</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>65</td>
<td>1</td>
<td>EVAPI</td>
<td>s</td>
<td>surface evaporation (ice)</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>66</td>
<td>1</td>
<td>AHFLL</td>
<td>m</td>
<td>surface latent heat flux (land)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>67</td>
<td>1</td>
<td>AHFLW</td>
<td>m</td>
<td>surface latent heat flux (water)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>68</td>
<td>1</td>
<td>AHFLI</td>
<td>m</td>
<td>surface latent heat flux (ice)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>69</td>
<td>1</td>
<td>AHFSL</td>
<td>m</td>
<td>surface sensible heat flux (land)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>70</td>
<td>1</td>
<td>AHFSW</td>
<td>m</td>
<td>surface sensible heat flux (water)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>71</td>
<td>1</td>
<td>AHFSI</td>
<td>m</td>
<td>surface sensible heat flux (ice)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>72</td>
<td>1</td>
<td>AZ0L</td>
<td></td>
<td>surface roughness length (land)</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>73</td>
<td>1</td>
<td>AZ0W</td>
<td></td>
<td>surface roughness length (water)</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>74</td>
<td>1</td>
<td>AZ0I</td>
<td></td>
<td>surface roughness length (ice)</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>75</td>
<td>1</td>
<td>ALSOL</td>
<td></td>
<td>surface albedo (land)</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>76</td>
<td>1</td>
<td>ALSOW</td>
<td></td>
<td>surface albedo (water)</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>77</td>
<td>1</td>
<td>ALSOI</td>
<td></td>
<td>surface albedo (ice)</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>81</td>
<td>1</td>
<td>TMCHL</td>
<td>i</td>
<td>turbulent transfer coefficient of heat at the surface (land)</td>
<td></td>
<td></td>
</tr>
<tr>
<td>82</td>
<td>1</td>
<td>TMCHW</td>
<td>i</td>
<td>turbulent transfer coefficient of heat at the surface (water)</td>
<td></td>
<td></td>
</tr>
<tr>
<td>83</td>
<td>1</td>
<td>TMCHI</td>
<td>i</td>
<td>turbulent transfer coefficient of heat at the surface (ice)</td>
<td></td>
<td></td>
</tr>
<tr>
<td>84</td>
<td>1</td>
<td>QDBL</td>
<td></td>
<td>specific humidity surface (land)</td>
<td>[kg/kg]</td>
<td>m</td>
</tr>
<tr>
<td>85</td>
<td>1</td>
<td>QDBW</td>
<td></td>
<td>specific humidity surface (water)</td>
<td>[kg/kg]</td>
<td>m</td>
</tr>
<tr>
<td>86</td>
<td>1</td>
<td>QDBI</td>
<td></td>
<td>specific humidity surface (ice)</td>
<td>[kg/kg]</td>
<td></td>
</tr>
<tr>
<td>87</td>
<td>1</td>
<td>BFLHSL</td>
<td>m</td>
<td>surface sensible heat flux (land) (= 69)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>88</td>
<td>1</td>
<td>BFLHSW</td>
<td>m</td>
<td>surface sensible heat flux (water) (= 70)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>89</td>
<td>1</td>
<td>BFLHSI</td>
<td>m</td>
<td>surface sensible heat flux (ice) (= 71)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>90</td>
<td>1</td>
<td>BFLQDSL</td>
<td>m</td>
<td>surface latent heat flux (land) (= 66)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>91</td>
<td>1</td>
<td>BFLQDSW</td>
<td>m</td>
<td>surface latent heat flux (water) (= 67)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>92</td>
<td>1</td>
<td>BFLQDSI</td>
<td>m</td>
<td>surface latent heat flux (ice) (= 68)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>93</td>
<td>1</td>
<td>AHFICE</td>
<td>m</td>
<td>sea-ice: conductive heat</td>
<td>[W/m]</td>
<td>m</td>
</tr>
<tr>
<td>94</td>
<td>1</td>
<td>QRES</td>
<td>m</td>
<td>residual heat flux for melting sea ice</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>95</td>
<td>1</td>
<td>SRFL</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>96</td>
<td>1</td>
<td>QDBOXS</td>
<td>m</td>
<td>horizontal transport of water vapour</td>
<td>[kg/m²]</td>
<td>m</td>
</tr>
<tr>
<td>97</td>
<td>1</td>
<td>QWBOXS</td>
<td>m</td>
<td>horizontal transport of cloud water</td>
<td>[kg/m²]</td>
<td>m</td>
</tr>
<tr>
<td>98</td>
<td>1</td>
<td>EKBOXS</td>
<td>m</td>
<td>horizontal transport of kinetic energy</td>
<td>[(3600*J)/m²]</td>
<td>m</td>
</tr>
<tr>
<td>99</td>
<td>1</td>
<td>FHBOXS</td>
<td>m</td>
<td>horizontal transport of sensible heat</td>
<td>[(3600*J)/m²]</td>
<td>m</td>
</tr>
<tr>
<td>100</td>
<td>1</td>
<td>FIBOXS</td>
<td>m</td>
<td>horizontal transport of potential energy</td>
<td>[(3600*J)/m²]</td>
<td>m</td>
</tr>
<tr>
<td>101</td>
<td>1</td>
<td>TLAMBDA</td>
<td></td>
<td>heat conductivity of dry soil</td>
<td>[W/(K*m)]</td>
<td>m</td>
</tr>
<tr>
<td>102</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>103</td>
<td>1</td>
<td>DLAMBDA</td>
<td></td>
<td>parameter for increasing the heat conductivity of the soil due to soil moisture (TLAMBDA+DLAMBDA gives the heat conductivity of saturated soil)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>104</td>
<td>1</td>
<td>PORVOL</td>
<td></td>
<td>pore volume</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>105</td>
<td>1</td>
<td>FCAP</td>
<td></td>
<td>field capacity of soil</td>
<td>[m³/m³]</td>
<td></td>
</tr>
<tr>
<td>106</td>
<td>1</td>
<td>WI3</td>
<td></td>
<td>fraction of frozen soil (layers analogous soil temp.)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>107</td>
<td>1</td>
<td>WI4</td>
<td></td>
<td>fraction of frozen soil (layers analogous soil temp.)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>108</td>
<td>1</td>
<td>WI5</td>
<td></td>
<td>fraction of frozen soil (layers analogous soil temp.)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>109</td>
<td>1</td>
<td>WI</td>
<td></td>
<td>fraction of frozen soil (layers analogous soil temp.)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>110</td>
<td>1</td>
<td>WICL</td>
<td></td>
<td>fraction of frozen soil (layers analogous soil temp.)</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>111</td>
<td></td>
<td>TSGECH</td>
<td></td>
<td>GLACIER: Surface temperature of glaciated fraction</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>112</td>
<td>1</td>
<td>QDB</td>
<td></td>
<td>specific humidity surface</td>
<td>[kg/kg]</td>
<td>m</td>
</tr>
<tr>
<td>113</td>
<td></td>
<td>AZ0G</td>
<td></td>
<td>GLACIER: Surface roughness length of glaciated fraction</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>114</td>
<td></td>
<td>TMCHG</td>
<td></td>
<td>GLACIER: Turbulent exchange coefficient for sensible and latent heat on glaciated fraction</td>
<td></td>
<td></td>
</tr>
<tr>
<td>115</td>
<td></td>
<td>AHFSG</td>
<td></td>
<td>GLACIER: Sensible heat flux on glaciated fraction (VDIFF)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>116</td>
<td></td>
<td>BFLHSG</td>
<td></td>
<td>GLACIER: Sensible heat flux on glaciated fraction (PROGEXP)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>117</td>
<td></td>
<td>BFLQDSG</td>
<td></td>
<td>GLACIER: Latent heat flux on glaciated fraction (PROGEXP)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>118</td>
<td></td>
<td>EVAPG</td>
<td></td>
<td>GLACIER: Evaporation on glaciated fraction (reference area: glaciated area)</td>
<td>[mm]</td>
<td></td>
</tr>
<tr>
<td>119</td>
<td></td>
<td>QDBG</td>
<td></td>
<td>GLACIER: Specific humidity over glaciated fraction</td>
<td>[kg/kg]</td>
<td></td>
</tr>
<tr>
<td>120</td>
<td></td>
<td>USTRG</td>
<td></td>
<td>GLACIER: Surface u-stress over glaciated fraction</td>
<td>[Pa*s]</td>
<td></td>
</tr>
<tr>
<td>121</td>
<td></td>
<td>VSTRG</td>
<td></td>
<td>GLACIER: Surface v-stress over glaciated fraction</td>
<td>[Pa*s]</td>
<td></td>
</tr>
<tr>
<td>122</td>
<td></td>
<td>ALSOG</td>
<td></td>
<td>GLACIER: Surface albedo of glaciated fraction</td>
<td>[]</td>
<td></td>
</tr>
<tr>
<td>123</td>
<td></td>
<td>SNG</td>
<td></td>
<td>GLACIER: Snow depth on glaciated fraction</td>
<td>[m w.e.]</td>
<td></td>
</tr>
<tr>
<td>124</td>
<td></td>
<td>TSNG</td>
<td></td>
<td>GLACIER: Snow temperature on glaciated fraction</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>125</td>
<td></td>
<td>SNAGEL</td>
<td></td>
<td>GLACIER: Snow age on non-glaciated fraction</td>
<td>[days]</td>
<td></td>
</tr>
<tr>
<td>126</td>
<td></td>
<td>SNAGEG</td>
<td></td>
<td>GLACIER: Snow age on glaciated fraction</td>
<td>[days]</td>
<td></td>
</tr>
<tr>
<td>127</td>
<td></td>
<td>SNMDL</td>
<td></td>
<td>GLACIER: Mean snow depth on non-glaciated fraction during SNAGEL</td>
<td>[m w.e.]</td>
<td></td>
</tr>
<tr>
<td>128</td>
<td></td>
<td>SNMDG</td>
<td></td>
<td>GLACIER: Mean snow depth on glaciated fraction during SNAGEG</td>
<td>[m w.e.]</td>
<td></td>
</tr>
<tr>
<td>129</td>
<td>1</td>
<td>FIB</td>
<td></td>
<td>surface geopotential (orography)</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>130</td>
<td>nl</td>
<td>T</td>
<td></td>
<td>temperature</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>131</td>
<td>nl</td>
<td>U</td>
<td>c</td>
<td>u-velocity</td>
<td>[m/s]</td>
<td></td>
</tr>
<tr>
<td>132</td>
<td>nl</td>
<td>V</td>
<td>c</td>
<td>v-velocity</td>
<td>[m/s]</td>
<td></td>
</tr>
<tr>
<td>133</td>
<td>nl</td>
<td>QD</td>
<td></td>
<td>specific humidity</td>
<td>[kg/kg]</td>
<td></td>
</tr>
<tr>
<td>134</td>
<td>1</td>
<td>PS</td>
<td></td>
<td>Surface pressure</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>135</td>
<td>pl</td>
<td>OMEGA**</td>
<td></td>
<td>Vertical velocity</td>
<td>[Pa/s]</td>
<td></td>
</tr>
<tr>
<td>136</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>137</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>138</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>139</td>
<td>1</td>
<td>TS</td>
<td></td>
<td>surface temperature (mean over gridbox)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>140</td>
<td>1</td>
<td>WS</td>
<td></td>
<td>soil wetness</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>141</td>
<td>1</td>
<td>SN</td>
<td></td>
<td>snow depth</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>142</td>
<td>1</td>
<td>APRL</td>
<td>s</td>
<td>large scale precipitation</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>143</td>
<td>1</td>
<td>APRC</td>
<td>s</td>
<td>convective precipitation</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>144</td>
<td>1</td>
<td>APRS</td>
<td>s</td>
<td>snow fall</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>145</td>
<td>1</td>
<td>VDIS</td>
<td>m</td>
<td>boundary layer dissipation</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>146</td>
<td>1</td>
<td>AHFS</td>
<td>m</td>
<td>surface sensible heat flux</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>147</td>
<td>1</td>
<td>AHFL</td>
<td>m</td>
<td>surface latent heat flux</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>148</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>149</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>150</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>151</td>
<td>1</td>
<td>PSRED</td>
<td></td>
<td>mean sea level pressure</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>152</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>153</td>
<td>nl</td>
<td>QW</td>
<td></td>
<td>liquid water content</td>
<td>[kg/kg]</td>
<td></td>
</tr>
<tr>
<td>154</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>155</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>156</td>
<td>nl</td>
<td>FI</td>
<td></td>
<td>geopotential height</td>
<td>[m]</td>
<td></td>
</tr>
<tr>
<td>157</td>
<td>pl</td>
<td>RELHUM</td>
<td></td>
<td>relative humidity (only an output variable of the pressure interpolation routine as 'REL HUM ' in the namelist)</td>
<td>[%]</td>
<td></td>
</tr>
<tr>
<td>158</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>159</td>
<td>1</td>
<td>USTAR3</td>
<td>m</td>
<td>ustar³</td>
<td>[m³/s³]</td>
<td>m</td>
</tr>
<tr>
<td>160</td>
<td>1</td>
<td>RUNOFF</td>
<td>s</td>
<td>total runoff (surface runoff PLUS drainage !!)</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>161</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>162</td>
<td>nl</td>
<td>ACLC</td>
<td></td>
<td>cloud cover (see also 223)</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>163</td>
<td>1</td>
<td>ACLCV</td>
<td></td>
<td>total cloud cover (see also 164)</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>164</td>
<td>1</td>
<td>ACLCOV</td>
<td>m</td>
<td>total cloud cover</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>165</td>
<td>1</td>
<td>U10</td>
<td>m x</td>
<td>10m u-velocity</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>166</td>
<td>1</td>
<td>V10</td>
<td>m x</td>
<td>10m v-velocity</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>167</td>
<td>1</td>
<td>TEMP2</td>
<td>m</td>
<td>2m temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>168</td>
<td>1</td>
<td>DEW2</td>
<td>m</td>
<td>2m dew point temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>169</td>
<td>1</td>
<td>TSURF</td>
<td>m</td>
<td>surface temperature (land) (see also 54)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>170</td>
<td>1</td>
<td>TD</td>
<td></td>
<td>deep soil temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>171</td>
<td>1</td>
<td>WIND10</td>
<td>m</td>
<td>10m windspeed</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>172</td>
<td>1</td>
<td>BLA</td>
<td></td>
<td>land sea mask</td>
<td>[fract.]</td>
<td></td>
</tr>
<tr>
<td>173</td>
<td>1</td>
<td>AZ0</td>
<td></td>
<td>surface roughness length</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>174</td>
<td>1</td>
<td>ALB</td>
<td></td>
<td>surface background albedo</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>175</td>
<td>1</td>
<td>ALBEDO</td>
<td></td>
<td>surface albedo</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>176</td>
<td>1</td>
<td>SRADS</td>
<td>m</td>
<td>net surface solar radiation</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>177</td>
<td>1</td>
<td>TRADS</td>
<td>m</td>
<td>net surface thermal radiation</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>178</td>
<td>1</td>
<td>SRAD0</td>
<td>m</td>
<td>net top solar radiation</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>179</td>
<td>1</td>
<td>TRAD0</td>
<td>m</td>
<td>top thermal radiation (OLR)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>180</td>
<td>1</td>
<td>USTR</td>
<td>m</td>
<td>surface u-stress</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>181</td>
<td>1</td>
<td>VSTR</td>
<td>m</td>
<td>surface v-stress</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>182</td>
<td>1</td>
<td>EVAP</td>
<td>s</td>
<td>surface evaporation</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>183</td>
<td>1</td>
<td>TDCL</td>
<td></td>
<td>soil temperature (see description below)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>184</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>185</td>
<td>1</td>
<td>SRAFS</td>
<td>m</td>
<td>net surf. solar radiation (clear sky)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>186</td>
<td>1</td>
<td>TRAFS</td>
<td>m</td>
<td>net surf. thermal radiation (clear sky)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>187</td>
<td>1</td>
<td>SRAF0</td>
<td>m</td>
<td>net top solar radiation (clear sky)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>188</td>
<td>1</td>
<td>TRAF0</td>
<td>m</td>
<td>net top thermal radiation (clear sky)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>189</td>
<td>1</td>
<td>SCLFS</td>
<td>m</td>
<td>surface solar cloud forcing</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>190</td>
<td>1</td>
<td>TCLFS</td>
<td>m</td>
<td>surface thermal cloud forcing</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>191</td>
<td>1</td>
<td>SCLF0</td>
<td>m</td>
<td>top solar cloud forcing</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>192</td>
<td>1</td>
<td>TCLF0</td>
<td>m</td>
<td>top thermal cloud forcing</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>193</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>194</td>
<td>1</td>
<td>WL</td>
<td></td>
<td>skin reservoir content</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>195</td>
<td>1</td>
<td>USTRGW</td>
<td>m</td>
<td>u-gravity wave stress</td>
<td>[Pa]</td>
<td></td>
</tr>
<tr>
<td>196</td>
<td>1</td>
<td>VSTRGW</td>
<td>m</td>
<td>v-gravity wave stress</td>
<td>[Pa]</td>
<td></td>
</tr>
<tr>
<td>197</td>
<td>1</td>
<td>VDISGW</td>
<td>m</td>
<td>gravity wave dissipation</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>198</td>
<td>1</td>
<td>VGRAT</td>
<td></td>
<td>vegetation ratio</td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>199</td>
<td>1</td>
<td>VAROR</td>
<td></td>
<td>orographic variance (for surface runoff)</td>
<td></td>
<td></td>
</tr>
<tr>
<td>200</td>
<td>1</td>
<td>VLT</td>
<td></td>
<td>leaf area index</td>
<td>[m²/m²]</td>
<td>m</td>
</tr>
<tr>
<td>201</td>
<td>1</td>
<td>T2MAX</td>
<td></td>
<td>maximum 2m-temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>202</td>
<td>1</td>
<td>T2MIN</td>
<td></td>
<td>minimum 2m-temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>203</td>
<td>1</td>
<td>SRAD0U</td>
<td>m</td>
<td>top solar radiation upward</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>204</td>
<td>1</td>
<td>SRADSU</td>
<td>m</td>
<td>surface solar radiation upward</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>205</td>
<td>1</td>
<td>TRADSU</td>
<td>m</td>
<td>surface thermal radiation upward</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>206</td>
<td>1</td>
<td>TSN</td>
<td></td>
<td>snow temperature (see description below)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>207</td>
<td>1</td>
<td>TD3</td>
<td></td>
<td>soil temperature (see description below)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>208</td>
<td>1</td>
<td>TD4</td>
<td></td>
<td>soil temperature (see description below)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>209</td>
<td>1</td>
<td>TD5</td>
<td></td>
<td>soil temperature (see description below)</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>210</td>
<td>1</td>
<td>SEAICE</td>
<td></td>
<td>sea ice cover</td>
<td>[fract.]</td>
<td>m</td>
</tr>
<tr>
<td>211</td>
<td>1</td>
<td>SICED</td>
<td></td>
<td>sea ice depth</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>212</td>
<td>1</td>
<td>FOREST</td>
<td></td>
<td>vegetation type</td>
<td></td>
<td></td>
</tr>
<tr>
<td>213</td>
<td>1</td>
<td>TEFF</td>
<td></td>
<td>(effective) sea-ice skin temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>214</td>
<td>1</td>
<td>TSMAX</td>
<td></td>
<td>maximum surface temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>215</td>
<td>1</td>
<td>TSMIN</td>
<td></td>
<td>minimum surface temperature</td>
<td>[K]</td>
<td>m</td>
</tr>
<tr>
<td>216</td>
<td>1</td>
<td>WIMAX</td>
<td></td>
<td>maximum 10m-wind speed (w/o gusts)</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>217</td>
<td>1</td>
<td>TOPMAX</td>
<td></td>
<td>maximum height of convective cloud tops</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>218</td>
<td>1</td>
<td>SNMEL</td>
<td>s</td>
<td>snow melt</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>219</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>220</td>
<td>1</td>
<td>TSLIN</td>
<td>m</td>
<td>land: residual surface heat budget sea-ice: conductive heat flux</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>221</td>
<td>1</td>
<td>DSNAC</td>
<td>s</td>
<td>snow depth change</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>222</td>
<td>1</td>
<td>EMTER</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>223</td>
<td>nl</td>
<td>ACLCAC</td>
<td>m</td>
<td>cloud cover</td>
<td>[fract.]</td>
<td></td>
</tr>
<tr>
<td>224</td>
<td>nl</td>
<td>TKE</td>
<td></td>
<td>turbulent kinetic energy</td>
<td></td>
<td></td>
</tr>
<tr>
<td>225</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>226</td>
<td>1</td>
<td>FAO</td>
<td></td>
<td>FAO data set (soil data flags)</td>
<td>[0...6.]</td>
<td></td>
</tr>
<tr>
<td>227</td>
<td>1</td>
<td>RGCGN</td>
<td></td>
<td>heat capacity of soil</td>
<td></td>
<td></td>
</tr>
<tr>
<td>228</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>229</td>
<td>1</td>
<td>WSMX</td>
<td></td>
<td>field capacity of soil</td>
<td>[m³/m³]</td>
<td></td>
</tr>
<tr>
<td>230</td>
<td>1</td>
<td>QVI</td>
<td>m</td>
<td>vertically integrated specific humidity</td>
<td>[kg/m²]</td>
<td>m</td>
</tr>
<tr>
<td>231</td>
<td>1</td>
<td>ALWCVI</td>
<td>m</td>
<td>vertically integrated liquid water cont.</td>
<td>[kg/m²]</td>
<td>m</td>
</tr>
<tr>
<td>232</td>
<td>1</td>
<td>GLAC</td>
<td></td>
<td>glacier mask (0.: no</td>
<td>1.: yes)</td>
<td></td>
</tr>
<tr>
<td>233</td>
<td></td>
<td></td>
<td>not free</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>251</td>
<td>1</td>
<td></td>
<td></td>
<td>Kevin Sieck</td>
<td>[BMI]</td>
<td></td>
</tr>
<tr>
<td>252</td>
<td></td>
<td>SNMELG</td>
<td></td>
<td>GLACIER: Snow melt on glaciated fraction (reference area: total land area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>253</td>
<td>1</td>
<td>PHI</td>
<td><ul>
<li></li>
</ul></td>
<td>latitude in real coordinates</td>
<td>[deg. N]</td>
<td></td>
</tr>
<tr>
<td>254</td>
<td>1</td>
<td>RLA</td>
<td><ul>
<li></li>
</ul></td>
<td>longitude in real coordinates</td>
<td>[deg. E]</td>
<td></td>
</tr>
<tr>
<td>255</td>
<td></td>
<td>GLIMELT</td>
<td></td>
<td>GLACIER: Ice melt on glaciated fraction (reference area: total land area)</td>
<td>[mm w.e.]</td>
<td></td>
</tr>
<tr>
<td>256</td>
<td></td>
<td>TRADSGI</td>
<td></td>
<td>GLACIER: Surface incoming thermal radiation on glaciated fraction</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>257</td>
<td></td>
<td>TRADSGO</td>
<td></td>
<td>GLACIER: Surface outgoing thermal radiation on glaciated fraction</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>258</td>
<td></td>
<td>AHFLG</td>
<td></td>
<td>GLACIER: Latent heat flux on glaciated fraction (VDIFF)</td>
<td>[W/m²]</td>
<td></td>
</tr>
<tr>
<td>259</td>
<td></td>
<td>GLDLAST</td>
<td></td>
<td>GLACIER: Ice thickness after last area adjustment (IGLAAM=2)</td>
<td>[m w.e.]</td>
<td></td>
</tr>
<tr>
<td>260</td>
<td>1</td>
<td>APRT</td>
<td>s</td>
<td>Total Precipitation</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>261</td>
<td>1</td>
<td>AHUM2</td>
<td>m</td>
<td>2m absolute humidity</td>
<td>[kg/m**3]</td>
<td>m</td>
</tr>
<tr>
<td>262</td>
<td>1</td>
<td>SRADG</td>
<td>m</td>
<td>global radiation</td>
<td>[W/m**2]</td>
<td>m</td>
</tr>
<tr>
<td>265</td>
<td>1</td>
<td>U10ER</td>
<td>m y</td>
<td>10m u-velocity</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>266</td>
<td>1</td>
<td>V10ER</td>
<td>m y</td>
<td>10m v-velocity</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>271</td>
<td>1</td>
<td>GHPBL</td>
<td></td>
<td>height of the planetary boundary layer</td>
<td>[m]</td>
<td>m</td>
</tr>
<tr>
<td>272</td>
<td>1</td>
<td>BETA</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>273</td>
<td>1</td>
<td>WMINLOK</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>274</td>
<td>1</td>
<td>WMAXLOK</td>
<td>i</td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>275</td>
<td>1</td>
<td>VBM10M</td>
<td></td>
<td>maximum of the expected gust velocity near the surface</td>
<td>[m/s]</td>
<td>m</td>
</tr>
<tr>
<td>276</td>
<td>1</td>
<td>CAPE</td>
<td>?</td>
<td>convective available potential energy (CAPE)</td>
<td>[?]</td>
<td>m</td>
</tr>
<tr>
<td>281</td>
<td>nl</td>
<td>PINT</td>
<td></td>
<td>non-hydrostatic pressure</td>
<td></td>
<td></td>
</tr>
<tr>
<td>282</td>
<td>nl</td>
<td>DWDT</td>
<td></td>
<td>non-hydrostatic acceleration</td>
<td></td>
<td></td>
</tr>
<tr>
<td>283</td>
<td>nl</td>
<td>W</td>
<td></td>
<td>non-hydrostatic vertical velocity</td>
<td></td>
<td></td>
</tr>
<tr>
<td>284</td>
<td>1</td>
<td>SVHCAP</td>
<td></td>
<td>vol. heat capacity of dry soil</td>
<td>[J/(m³*K)]</td>
<td></td>
</tr>
<tr>
<td>285</td>
<td>1</td>
<td>SLAMBDA</td>
<td></td>
<td>heat conductivity of dry soil</td>
<td>[J/(m³*K)]</td>
<td></td>
</tr>
<tr>
<td>296</td>
<td>nl</td>
<td>ADVECR</td>
<td></td>
<td></td>
<td>kg/[m²*s]</td>
<td></td>
</tr>
<tr>
<td>297</td>
<td>nl</td>
<td>ADVECS</td>
<td></td>
<td></td>
<td>kg/[m²*s]</td>
<td></td>
</tr>
<tr>
<td>298</td>
<td>nl</td>
<td>ADVELR</td>
<td></td>
<td></td>
<td>kg/[m²*s]</td>
<td></td>
</tr>
<tr>
<td>299</td>
<td>nl</td>
<td>ADVELS</td>
<td></td>
<td></td>
<td>kg/[m²*s]</td>
<td></td>
</tr>
<tr>
<td>301</td>
<td>1</td>
<td>ESNOW</td>
<td></td>
<td>Evaporation over snow at the surface</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>302</td>
<td>1</td>
<td>ESKIN</td>
<td></td>
<td>Evaporation from skin reservoir at the surface</td>
<td>[mm]</td>
<td>m</td>
</tr>
<tr>
<td>303</td>
<td>1</td>
<td>ERES</td>
<td></td>
<td></td>
<td></td>
<td>m</td>
</tr>
<tr>
<td>317</td>
<td>1</td>
<td>VFC</td>
<td></td>
<td>volumetric soil field capacity</td>
<td>[m/m]</td>
<td></td>
</tr>
<tr>
<td>318</td>
<td>1</td>
<td>VPWP</td>
<td></td>
<td>volumetric soil permanent wilting point</td>
<td>[m/m]</td>
<td></td>
</tr>
<tr>
<td>319</td>
<td>1</td>
<td>SPSI</td>
<td></td>
<td>soil pore size distribution index</td>
<td>[ ]</td>
<td></td>
</tr>
<tr>
<td>334</td>
<td>nl</td>
<td>QI</td>
<td></td>
<td>cloud ice</td>
<td>[kg/kg]</td>
<td></td>
</tr>
<tr>
<td>336</td>
<td>1</td>
<td>QIVI</td>
<td></td>
<td>vertically integrated cloud ice</td>
<td>[kg/m²]</td>
<td>m</td>
</tr>
<tr>
<td>337</td>
<td>1</td>
<td>QIBOXS</td>
<td></td>
<td>horizontal transport of cloud ice</td>
<td>[kg/m²]</td>
<td></td>
</tr>
<tr>
<td>416</td>
<td>1</td>
<td>QDB2</td>
<td></td>
<td>2m specific humidity</td>
<td>[kg/kg]</td>
<td>m</td>
</tr>
<tr>
<td>417</td>
<td></td>
<td>VAP2</td>
<td></td>
<td>2m vapour pressure</td>
<td>[Pa]</td>
<td>m</td>
</tr>
<tr>
<td>432</td>
<td>pl</td>
<td>PTEMP</td>
<td></td>
<td>potential temperature (not an output variable)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>433</td>
<td>nl</td>
<td>RPR</td>
<td>s</td>
<td>warm cloud rain production</td>
<td>[?]</td>
<td></td>
</tr>
<tr>
<td>434</td>
<td>nl</td>
<td>EVPAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>435</td>
<td>nl</td>
<td>XLEVAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>436</td>
<td>nl</td>
<td>XIEVAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>437</td>
<td>nl</td>
<td>DEPAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>438</td>
<td>nl</td>
<td>SUBAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>439</td>
<td>nl</td>
<td>XISUBAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>440</td>
<td>nl</td>
<td>SMLTAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>441</td>
<td>nl</td>
<td>IMLTAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>442</td>
<td>nl</td>
<td>XIMLTAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>443</td>
<td>nl</td>
<td>FRLAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>444</td>
<td>nl</td>
<td>SPRAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>445</td>
<td>nl</td>
<td></td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>446</td>
<td>1</td>
<td>WINDDIR</td>
<td></td>
<td>wind direction in 10m</td>
<td>[°]</td>
<td></td>
</tr>
<tr>
<td>447</td>
<td>1</td>
<td>RELHUM2</td>
<td></td>
<td>relative humidity in 2m</td>
<td>[%]</td>
<td></td>
</tr>
<tr>
<td>448</td>
<td>nl</td>
<td>SACL1AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>449</td>
<td>nl</td>
<td>SACL2AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>450</td>
<td>nl</td>
<td>RAC1AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>451</td>
<td>nl</td>
<td>RAC2AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>452</td>
<td>nl</td>
<td>SAUTAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>453</td>
<td>nl</td>
<td>RAUTAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>454</td>
<td>nl</td>
<td>CLCP1LC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>455</td>
<td>nl</td>
<td>CNDAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>456</td>
<td>1</td>
<td>BFLHS</td>
<td>m</td>
<td>surface sensible heat flux (=146)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>457</td>
<td>1</td>
<td>BFLQDS</td>
<td>m</td>
<td>surface latent heat flux (=147)</td>
<td>[W/m²]</td>
<td>m</td>
</tr>
<tr>
<td>458</td>
<td>1</td>
<td>WBT</td>
<td>m</td>
<td>wet bulb temperature (not a model variable)</td>
<td>[K]</td>
<td></td>
</tr>
<tr>
<td>459</td>
<td>nl</td>
<td>SACI1AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>460</td>
<td>nl</td>
<td>SACI2AC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>461</td>
<td>1</td>
<td>TMCM</td>
<td></td>
<td>turbulent transfer coefficient of momentum at the surface</td>
<td></td>
<td></td>
</tr>
<tr>
<td>462</td>
<td>1</td>
<td>TMCH</td>
<td></td>
<td>turbulent transfer coefficient of heat at the surface</td>
<td></td>
<td></td>
</tr>
<tr>
<td>463</td>
<td>nl</td>
<td>SEDAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>464</td>
<td>nl</td>
<td>TTELSAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>465</td>
<td>nl</td>
<td>QTELSAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>466</td>
<td>nl</td>
<td>XTELSAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>467</td>
<td>nl</td>
<td>XITELSAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>468</td>
<td>nl</td>
<td>TTECAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>469</td>
<td>nl</td>
<td>QTECAC</td>
<td></td>
<td></td>
<td></td>
<td></td>
</tr>
<tr>
<td>614</td>
<td>1</td>
<td>PHI</td>
<td></td>
<td>latitude in real coordinates</td>
<td>[deg. N]</td>
<td></td>
</tr>
<tr>
<td>615</td>
<td>1</td>
<td>RLA</td>
<td></td>
<td>longitude in real coordinates</td>
<td>[deg. E]</td>
<td></td>
</tr>
</tbody>
</table>

## Namelist of Input Parameters

Some variables are version specific. Please mention the dependence on specific REMO versions in the variable description below. All namelist variables are contained in the routine medea.f (without explanations, though).

\| l \| l \| p9cm \| l \| \[tab:remo_input\] Namelist & Parameter & Description & Datatype\
& & &

## Namelist for the Preprocessor

## Constants in REMO Physics

## Model Domains and Grids

REMO was originally developed for the European model domain. Through several projects and cooperations, REMO was further developed and used in other domains such as South America, Africa, North America, Asia (see Table \[tab:model_domains\]). In the evaluation studies, several model parameters were adapted to reproduce the present regional climate (Table \[tab:model_domains_parameters\]).

| Resolution | Name      | nx  | ny  | nz  | Description               |
|------------|-----------|-----|-----|-----|---------------------------|
| 0.44       | CORDEX044 | 129 | 121 | 27  | Eurocordex Domain         |
| 0.11       | EUROPA011 | 433 | 433 | 27  | Eurocordex Domain         |
| 0.44       | EAS044    | 217 | 181 | 27  | East Asia Cordex Domain   |
| 0.22       | EAS022    | 433 | 361 | 27  | East Asia Cordex Domain   |
| 0.44       | CLPB044   | 151 | 181 | 31  | South America CLPB Domain |

Table: Available Model Grids

| Domain        | Res. | ZDLAND-L | ZDLAND-O |
|---------------|------|----------|----------|
| Europe        | 0.44 | 7.5E+3   | 7.5E+3   |
| Europe        | 0.11 | 7.5E+3   | 7.5E+3   |
| Africa        | 0.44 | 2.0E+4   | 1.5E+4   |
| South Asia    | 0.44 | 2.5E+4   | 3.0E+4   |
| South America | 0.44 | 7.5E+3   | 7.5E+3   |
| North America | 0.44 | 7.5E+3   | 7.5E+3   |

Table: REMO Model Parameters

In addition to the tables indicated, some domain-specific functions were introduced to reduce model biases in regions such as South America and West Asia.

### South America

In vdiff.f, Line 515 is commented out:

    > C      ZPLMIN=0.35
    > C ARCR: changed wilting point to locate forested region e.g. in the Amazon basin 

And the following lines were added after Line 783:

    > C condition for ZPLMIN from 0.35 to 0.1 (in forested region)
    > C arcr, 2014-08-19 changed the ZPLMIN to lowest possible (0.01)
    >           IF (PVLT(JL).GE.8.) THEN
    >               ZPLMIN=0.01
    >           ELSE
    >               ZPLMIN=0.35
    >           ENDIF

    > C condition for ZPLMIN          
    >           IF (PVLT(JL).GE.8.) THEN
    >               ZPLMIN=0.1
    >           ELSE
    >               ZPLMIN=0.35
    >           ENDIF

### West Asia

In init.f, Line 108 to 139 were modified:

    108,109
    >           RGCGN(I)=1.28E+06
    >           TLAMBDA(I)=2.34E-7
    114,115
    >           RGCGN(I)=1.35E+06
    >           TLAMBDA(I)=2.07E-7
    120,121
    >           RGCGN(I)=1.42E+06
    >           TLAMBDA(I)=1.76E-7
    126,127
    >           RGCGN(I)=1.5E+06
    >           TLAMBDA(I)=1.4E-7
    132,133
    >           RGCGN(I)=1.63E+06
    >           TLAMBDA(I)=1.1E-7
    138,139
    >           RGCGN(I)=0.58E+06
    >           TLAMBDA(I)=1.03E-7

## Grid Decomposition

(0,0) grid (12,12); (0,0) – (12,0); (0,0) – (0,12); (12,0) – (12,12); (0,12) – (12,12);

## REMO Model Parameters

## Possible domain sizes

Here you will find a list of possible domain sizes up to 600 gridboxes per dimension (these are the so called magic numbers). Due to a fft function in REMO only domain sizes with certain characteristics are allowed. The formula is the following:

<a id="equ:domain"></a>

$$
\begin{equation}
\label{equ:domain}
l=2^{n} 3^{m} 5^{o} +1
\end{equation}
$$

with $l$ the number of gridboxes in x or y direction, $n$ = 1,2,3,... , $m$ and $o$ = 0,1,2,3,...

Possible numbers of gridboxes are:

3 5 7 9 11 13 17 19 21 25 31 33 37 41 49 51 55 61 65 73 81 91 97 101 109 121 129 145 151 161 163 181 193 201 217 241 251 257 271 289 301 321 325 361 385 401 433 451 481 487 501 513 541 577 601 641 649 721 751 769 801 811 865 901 961 973 1001 1025 1081 1153 1201 1251 1281 1297 1351 1441 1459 1501 1537 1601 1621 1729 1801 1921 1945 2001 2049 2161 2251 2305 2401 2431 2501 2561 2593 2701 2881 2917 3001 3073 3201 3241 3457 3601 3751 3841 3889 4001 4051 4097 4321 4375 4501 4609 4801 4861 5001 5121 5185 5401 5761 5833 6001 6145 6251 6401 6481 6751 6913 7201 7291 7501 7681 7777 8001 8101 8641 8749 9001 9217 9601 9721 10001

(script for creating magic numbers is available in the BodLibKit)

## How to add a new tile

By default, REMO has 3 tiles land, sea and sea ice (active tiles). The structure for tiles is fully automatic in the sense that tile mean/sum variables are calculated over all tiles. Adding a new tile is not totally automatic and needs few steps. Also, there are two possible ways to add a new tile: active and passive approach. In active approach (currently the default 3 tiles) the tile will be always part of the calculations. In passive approach, the support for tile calculation is built, but it is being activated manually; for example, lake tile is a passive tile: the model has all the necessary code inside and it uses lake it only if lake model is active. Passive mode is the recommended approach for implementing a new tile. If active approach is chosen, please consult first with REMO developer team.

First of all, the default number of tiles is set in: :

    source/physics/land/Surface/SurfaceMain/EC4/kernel/mo_surface.f90
    INTEGER :: NFRAC=3

This should not be changed unless a new active tile is introduced. What needs to be changed for both approaches is the maximum number of tiles in: :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/mo_fraction.f90
    INTEGER, PARAMETER :: NFRAC_MAX = 4

Currently (2020) there are 4 possible tiles: land, sea, sea ice and lakes. If the lake model (see `sec_flake`) is active, the fourth tile is activated.

The next step is to add the fraction index to the list of possible fraction: :

    source/physics/land/Surface/SurfaceMain/EC4/kernel/mo_surface.f90
    ! Definition of surface fractions
    ! First the defaults ones:
    INTEGER, PARAMETER :: FR_SURFACE   = 0, FR_MEAN = 0, &
                          FR_LAND      = 1, &
                          FR_SEAWATER  = 2, &
                          FR_SEAICE    = 3
    ! Next here are possible additional tiles (add here new ones and
    ! setup them in their own setup modules). Give -1 by default:
    INTEGER ::            FR_LAKE      = -1

Here we can see how the lake index FR_LAKE is set to be by default a passive tile (index -1). If the tile one wants to add is an active tile, then the index can be set directly (like with FR_LAND, FR_SEAWATER and FR_SEAICE).

If the new tile changes the fraction of any existing tile, this has to be set in the tile update routine(s). The approach depends on whether the new tile is active or passive. If it is active, it is sufficient enough to change the subroutine `update_default_fractions` in :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/mo_fraction.f90

If the new tile is passive, one can follow the implementation of FLake. First create an empty update routine (in your destination folder) similarly as with lake implementation: :

    source/physics/land/Lake/update_lake_fraction.f90

Next, set up the call for this routine: :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/mo_fraction.f90
    subroutine update_fractions
      !
      ! This subroutine updates the fraction related variables from the
      ! forcing data (if available). All tiles are updated even though
      ! they stay constant during a simulation (thus keeping the support
      ! for later implementations where the currently constant fraction
      ! of a tile can change)
      !
      ! First the default fractions
      call update_default_fractions
      !
      ! Second lakes (if present)
      call update_lake_fraction
      !
    end subroutine update_fractions

Create the update routine (to your destination folder) that will be called when the new tile is active: :

    source/physics/land/Lake/LakeMain/FLake/update_lake_fraction.f90

Take care that all real fraction values and logical fraction switches are updated according to your changes.

Next step is the most complicated one. The vertical diffusion routine works differently for different tiles and we have to set up the tiles according to their specifications. Again, there are two possible ways to do this: active or passive approach. In the active approach, the changes should be done in :

    source/physics/atmosphere/VerticalDiffusion/VerticalDiffusionMain/EC4/mo_vertical_diffusion.f90

What this file provides are the default subroutines for the land, sea and sea ice tiles. Whenever possible, the same subroutine is used for sea and sea ice tiles and in these case the `_h2o` suffix is used (otherwise the suffix is the tile name). Similarly, if a passive tile is introduced, the vertical diffusion routines need to be implemented. Lake implementation has this and can be found from :

    source/physics/land/Lake/LakeMain/FLake/kernel/mo_flake_vdiff.f90

In this file, those subroutines that lake tile cannot use from the default configuration (`mo_vertical_diffusion.f90`) are introduced. When adding a new tile, one should always check if the existing vertical diffusion routines can be used and when not, write the new ones.

Before looking in details what is actually needed for vertical diffusion, the linking process is explained. Each tile has some function pointers (in our case subroutine pointers) that need to be set. The list of these pointers can be found from type definition `TYPE :: surface_fraction` which is located in :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/mo_fraction.f90

The list is as follows: :

    ! Subroutine/Function pointers:
    !
    ! Dampfdruckes
    procedure(DaFu), pointer, nopass :: vdiff_DaFu => NULL()
    ! Surface humidity and virtual temperature
    procedure(HumVt), pointer, nopass :: vdiff_shvt => NULL()
    ! Wind increment
    procedure(wincr), pointer, nopass :: vdiff_wincr => NULL()
    ! Exchange coefficients
    procedure(exchgcargs), pointer, nopass :: vdiff_exchgcoeff => NULL()
    ! Roughness length
    procedure(rlength), pointer, nopass :: vdiff_rlength => NULL()
    ! Latent heat
    procedure(lahe), pointer, nopass :: vdiff_lahe => NULL()
    ! Heat flux
    procedure(hflux), pointer, nopass :: vdiff_hflux => NULL()

The pointers are nullified (`=> NULL()`) by default. In :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/init_fractions.f90

the actual subroutines from `mo_vertical_diffusion.f90` are linked. Here are a couple of examples: :

    ! Dampfdruckes
    srf_cells(FR_LAND    )%vdiff_DaFu  => DaFu_land
    srf_cells(FR_SEAWATER)%vdiff_DaFu  => DaFu_seawater
    srf_cells(FR_SEAICE  )%vdiff_DaFu  => DaFu_seaice

    ! Surface humidity and virtual temperature
    srf_cells(FR_LAND    )%vdiff_shvt  => humVtem_land
    srf_cells(FR_SEAWATER)%vdiff_shvt  => humVtem_h20
    srf_cells(FR_SEAICE  )%vdiff_shvt  => humVtem_h20

Similarly, in :

    source/physics/land/Lake/LakeMain/FLake/Lake_init.f90

the lake tile related subroutines from `mo_flake_vdiff.f90` are linked, for example: :

    ! Dampfdruckes function
    srf_cells(FR_LAKE)%vdiff_DaFu  => DaFu_lake
    !
    ! Surface humidity and virtual temperature
    srf_cells(FR_LAKE)%vdiff_shvt  => humVtem_h20

Now we go through in details the list of subroutines that needs to be linked (all default ones in `mo_vertical_diffusion.f90`). First on is the `vdiff_DaFu`. This subroutine tells what is the vapor pressure over the tile's surface. For all current tiles basically a check of whether the surface is frozen (vapor pressure over ice) or not (over water).

Next is the subroutine `vdiff_shvt` which calculates the surface humidity and virtual potential temperature. Here noticeable is that for land tile the calculation differs significantly.

Subroutine `vdiff_wincr` calculates the surface roughness length for heat.

Subroutine `vdiff_exchgcoeff` is used to calculate the exchange coefficients.

Subroutine `vdiff_rlength` is for updating the surface roughness length.

Subroutine `vdiff_lahe` sets the coefficient for latent heat in surface-atmosphere phase change

Finally, subroutine `vdiff_hflux` set the correct method for overall calculation of heat fluxes of the tile.

After all these subroutines are linked (or made and linked), the new tile is ready for use. There is, however, one thing that needs to be done if one want any output. All tile-wise variables are defined in the type `TYPE :: surface_fraction` in `mo_fractions.f90`. By default there is not output for any of these variables. The current I/O does not support directly the `TYPE` defined variable(s) and the output variables have to be defined separately and linked (using pointers) to the corresponding `TYPE` variable. Many of the output variables are set in :

    source/Memory/MemoryMain/mo_memory_main.f90

and they are linked in :

    source/physics/land/Surface/SurfaceMain/EC4/fraction/init_fractions.f90

For passive approach one can follow again the FLake implementation, where the output variables are defined in :

    source/physics/land/Lake/LakeMain/FLake/kernel/mo_memory_flake.f90

and linked in :

    source/physics/land/Lake/LakeMain/FLake/Lake_init.f90

[^1]: based on “Running REMO at Ouranos” by Sven Kotlarski

[^2]: based on “Running REMO at Ouranos” by Sven Kotlarski and “Hinweise für REMO Datenutzer”
