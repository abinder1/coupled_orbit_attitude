KPL/FK

TEME frame for SGP4 output (cspice_evsgp4)
===========================================================================

   SGP4 returns states in the true equator, mean equinox (TEME) frame of
   date, which SPICE does not define as a built-in frame. This kernel
   defines it the way SPICE's own type 10 SPK reader does (the private
   routine ZZTEME): the +Z axis is the true pole of date (IAU 1976
   precession, IAU 1980 nutation) and the +X axis is the mean equinox of
   date (IAU 1976 precession) projected onto the true equator. Vallado et
   al. 2006, "Revisiting Spacetrack Report #3", Appendix C, recommends the
   "of date" form used here.

   Load it with cspice_furnsh, then call
   cspice_pxform('COA_TEME', 'J2000', et).

   The two helper frames are the mean and true equator and equinox of date.
   They are INERTIAL: their rotation rate is left out of state
   transformations, as Vallado's TEME to J2000 conversion (eq. C-7) leaves
   it out of the velocity.

   Frame IDs come from the range NAIF sets aside for user frames
   (1400000 to 2000000).

\begindata

   FRAME_COA_MEAN_OF_DATE           =  1400001
   FRAME_1400001_NAME               = 'COA_MEAN_OF_DATE'
   FRAME_1400001_CLASS              =  5
   FRAME_1400001_CLASS_ID           =  1400001
   FRAME_1400001_CENTER             =  399
   FRAME_1400001_RELATIVE           = 'J2000'
   FRAME_1400001_DEF_STYLE          = 'PARAMETERIZED'
   FRAME_1400001_FAMILY             = 'MEAN_EQUATOR_AND_EQUINOX_OF_DATE'
   FRAME_1400001_PREC_MODEL         = 'EARTH_IAU_1976'
   FRAME_1400001_ROTATION_STATE     = 'INERTIAL'

   FRAME_COA_TRUE_OF_DATE           =  1400002
   FRAME_1400002_NAME               = 'COA_TRUE_OF_DATE'
   FRAME_1400002_CLASS              =  5
   FRAME_1400002_CLASS_ID           =  1400002
   FRAME_1400002_CENTER             =  399
   FRAME_1400002_RELATIVE           = 'J2000'
   FRAME_1400002_DEF_STYLE          = 'PARAMETERIZED'
   FRAME_1400002_FAMILY             = 'TRUE_EQUATOR_AND_EQUINOX_OF_DATE'
   FRAME_1400002_PREC_MODEL         = 'EARTH_IAU_1976'
   FRAME_1400002_NUT_MODEL          = 'EARTH_IAU_1980'
   FRAME_1400002_ROTATION_STATE     = 'INERTIAL'

   FRAME_COA_TEME                   =  1400003
   FRAME_1400003_NAME               = 'COA_TEME'
   FRAME_1400003_CLASS              =  5
   FRAME_1400003_CLASS_ID           =  1400003
   FRAME_1400003_CENTER             =  399
   FRAME_1400003_RELATIVE           = 'J2000'
   FRAME_1400003_DEF_STYLE          = 'PARAMETERIZED'
   FRAME_1400003_FAMILY             = 'TWO-VECTOR'
   FRAME_1400003_PRI_AXIS           = 'Z'
   FRAME_1400003_PRI_VECTOR_DEF     = 'CONSTANT'
   FRAME_1400003_PRI_FRAME          = 'COA_TRUE_OF_DATE'
   FRAME_1400003_PRI_SPEC           = 'RECTANGULAR'
   FRAME_1400003_PRI_VECTOR         = ( 0, 0, 1 )
   FRAME_1400003_SEC_AXIS           = 'X'
   FRAME_1400003_SEC_VECTOR_DEF     = 'CONSTANT'
   FRAME_1400003_SEC_FRAME          = 'COA_MEAN_OF_DATE'
   FRAME_1400003_SEC_SPEC           = 'RECTANGULAR'
   FRAME_1400003_SEC_VECTOR         = ( 1, 0, 0 )

\begintext
