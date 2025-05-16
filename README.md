Note: A detailed list of changes and instructions for connecting
github to NERSC are in the doc/ directory.


05/16/2025: Releasing version 3.1.2.  The biggest change is that
particles are now moving in (position, specific momentum = gamma*v)
space rather than (position, velocity) space.  See
doc/p3d-3.1.2_changes.txt for details.

05/26/2023: Releasing version 3.1.1.  The big change is the move to
perlmutter which required changes to accommodate the more finicky GNU
compiler.  And, of course, there are the usual addition and bugfixes.

3/30/2020: Setting up semantic versioning.  Version 3.0 (which should
have been 3.0.0) has been tagged on github.  A development branch has
been created to hold the possibly unstable current version of the
code.  Eventually version 3.1.0 will be released that will incorporate
all changes.  Create new file in doc, p3d-3.1.0_changes.txt

For future release be sure to: (1) Change the version written in
src/p3d.F90; (2) Add a file to doc/ noting changes; (3) Follow the
tagging rules described in doc/p3d-3.1.0_changes.txt so that the
master branch has the latest update with a reasonable number.

6/11/2014: If reading this on github, it might help to look through
the file P3D-PLASMA-PIC/doc/p3d-3.0_changes.txt for a brief tutorial
as to what has changed from version 2.2 and how to use github to get
your own version of the code.

11/5/2013: In the process of committing a new framework that will make
using github much more natural while using p3d. 

12/10/2012: Setting up "official" p3d repository. First commit of a
README file.

12/10/12: To use the code the following directory structure is
assumed: ~/p3d-2.2/ exists, with the subdirectories p3d-2.2/bin/,
p3d-2.2/prog/, and p3d-2.2/prog/src. The places this matters are:
1. makefile-yellowstone in the VPATH command 2. exp3d_speed. Search
for ROOT

For the easiest experience, create the directory structure as noted
above. Put all of the files except exp3d_speed in
p3d-2.2/prog/src. Put exp3d_speed in p3d-2.2/bin.

One final change needs to be made. In exp3d_speed search for RUNROOT
and change the username to the appropriate one.
