- **A Fanno-Rayleigh duct no longer reads choked just below its choking drive at a throat or a static exit (#1348).** The tau march's re-solve cuts its bracket at its own subsonic end. Where the excess was positive at both ends and no fold lay between them, it returned choked without reading the excess at G*, the flux whose exit pressure defines the choking drive. Two cases missed an unchoked root below G*:
  - At a throat the exit pressure rises again between G* and tau's sonic flux. With the corrected march (above), #1360's serghides throat duct took that path near its onset, and the flux jumped by 3.9e-9 there. It now jumps by 7.7e-11.
  - At an exit choke the cut stops up to 1e-12 in log G below G*, about 0.3 Pa of a static exit's drive. On GCC, #1161's cooled static duct read choked up to 0.225 Pa below its sonic drive. It now reads unchoked up to the sonic drive.

  The re-solve now reads the excess at G* whenever tau's march is still subsonic there.
