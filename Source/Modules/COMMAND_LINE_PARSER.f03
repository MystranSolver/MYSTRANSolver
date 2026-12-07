! ##################################################################################################################################
! Begin MIT license text.
! _______________________________________________________________________________________________________

! Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

! Permission is hereby granted, free of charge, to any person obtaining a copy of the Software and
! associated documentation files (the "Software"), to deal in the Software without restriction, including
! without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to
! the following conditions:

! The above copyright notice and this permission notice shall be included in all copies or substantial
! portions of the Software.

! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
! OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
! THE SOFTWARE.
! _______________________________________________________________________________________________________

! End MIT license text.

   MODULE COMMAND_LINE_PARSER

   USE PENTIUM_II_KIND, ONLY       :  LONG

   IMPLICIT NONE

   PRIVATE

   INTEGER(LONG), PARAMETER, PUBLIC :: CLI_RUN = 0, CLI_HELP = 1, CLI_VERSION = 2, CLI_LICENSES = 3

   PUBLIC :: PARSE_COMMAND_LINE

   CONTAINS

      SUBROUTINE PARSE_COMMAND_LINE ( FILNAM, SMP_VALUE, ACTION, ERROR_CODE, ERROR_MESSAGE )

      CHARACTER(LEN=*), INTENT(OUT)              :: FILNAM
      INTEGER(LONG), INTENT(OUT)                 :: SMP_VALUE, ACTION
      INTEGER(LONG), INTENT(OUT)                 :: ERROR_CODE
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT) :: ERROR_MESSAGE

      CHARACTER(LEN=:), ALLOCATABLE              :: ARG
      INTEGER(LONG)                              :: I, NARG
      LOGICAL                                    :: SMP_SEEN

! **********************************************************************************************************************************
      FILNAM = ' '
      SMP_VALUE = 0
      ACTION = CLI_RUN
      ERROR_CODE = 0
      ERROR_MESSAGE = ''
      SMP_SEEN = .FALSE.
      NARG = COMMAND_ARGUMENT_COUNT()
      IF (NARG == 0) RETURN

      CALL READ_ARGUMENT ( 1_LONG, ARG, ERROR_CODE, ERROR_MESSAGE )
      IF (LEN(ERROR_MESSAGE) /= 0) RETURN

      SELECT CASE (ARG)
      CASE ('--help', '-h')
         ACTION = CLI_HELP
      CASE ('--version')
         ACTION = CLI_VERSION
      CASE ('--licenses')
         ACTION = CLI_LICENSES
      CASE DEFAULT
         IF (LEN_TRIM(ARG) == 0) THEN
            ERROR_CODE = 97001
            ERROR_MESSAGE = 'THE INPUT DECK NAME MUST NOT BE EMPTY.'
            RETURN
         ENDIF
         IF (ARG(1:1) == '-' .OR. INDEX(ARG, '=') /= 0) THEN
            ERROR_CODE = 97002
            ERROR_MESSAGE = 'EXPECTED AN INPUT DECK NAME OR A STANDALONE OPTION, GOT "' // ARG // '".'
            RETURN
         ENDIF
         IF (LEN(ARG) > LEN(FILNAM)) THEN
            ERROR_CODE = 97003
            ERROR_MESSAGE = 'THE INPUT DECK NAME EXCEEDS THE SUPPORTED FILENAME LENGTH.'
            RETURN
         ENDIF
         FILNAM = ARG
      END SELECT

      IF (ACTION /= CLI_RUN) THEN
         IF (NARG /= 1) THEN
            ERROR_CODE = 97004
            ERROR_MESSAGE = 'OPTION "' // ARG // '" MUST BE USED ALONE.'
         ENDIF
         RETURN
      ENDIF

      DO I=2,NARG
         CALL READ_ARGUMENT ( I, ARG, ERROR_CODE, ERROR_MESSAGE )
         IF (LEN(ERROR_MESSAGE) /= 0) RETURN
         CALL PARSE_KEYWORD_ARGUMENT ( ARG, SMP_VALUE, SMP_SEEN, ERROR_CODE, ERROR_MESSAGE )
         IF (LEN(ERROR_MESSAGE) /= 0) RETURN
      ENDDO

      END SUBROUTINE PARSE_COMMAND_LINE


      SUBROUTINE READ_ARGUMENT ( I, ARG, ERROR_CODE, ERROR_MESSAGE )

      INTEGER(LONG), INTENT(IN)                  :: I
      INTEGER(LONG), INTENT(OUT)                 :: ERROR_CODE
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)  :: ARG, ERROR_MESSAGE

      INTEGER(LONG)                             :: NC_ARG, STATUS

! **********************************************************************************************************************************
      ERROR_MESSAGE = ''
      ERROR_CODE = 0
      CALL GET_COMMAND_ARGUMENT ( I, LENGTH=NC_ARG, STATUS=STATUS )
      IF (STATUS /= 0) THEN
         ERROR_CODE = 97000
         ERROR_MESSAGE = 'UNABLE TO RETRIEVE A COMMAND-LINE ARGUMENT.'
         RETURN
      ENDIF

      ALLOCATE(CHARACTER(LEN=NC_ARG) :: ARG)
      IF (NC_ARG == 0) RETURN
      CALL GET_COMMAND_ARGUMENT ( I, VALUE=ARG, STATUS=STATUS )
      IF (STATUS /= 0) THEN
         ERROR_CODE = 97000
         ERROR_MESSAGE = 'UNABLE TO RETRIEVE A COMMAND-LINE ARGUMENT.'
      ENDIF

      END SUBROUTINE READ_ARGUMENT


      SUBROUTINE PARSE_KEYWORD_ARGUMENT ( ARG, SMP_VALUE, SMP_SEEN, ERROR_CODE, ERROR_MESSAGE )

      CHARACTER(LEN=*), INTENT(IN)               :: ARG
      INTEGER(LONG), INTENT(INOUT)               :: SMP_VALUE
      LOGICAL, INTENT(INOUT)                     :: SMP_SEEN
      INTEGER(LONG), INTENT(OUT)                 :: ERROR_CODE
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)  :: ERROR_MESSAGE

      INTEGER(LONG)                             :: IEQ, STATUS

! **********************************************************************************************************************************
      ERROR_MESSAGE = ''
      ERROR_CODE = 0
      IEQ = INDEX(ARG, '=')
      IF (IEQ <= 1 .OR. IEQ == LEN(ARG)) THEN
         ERROR_CODE = 97005
         ERROR_MESSAGE = 'EXPECTED KEYWORD=VALUE AFTER THE INPUT DECK, GOT "' // ARG // '".'
         RETURN
      ENDIF

      SELECT CASE (ARG(:IEQ-1))
      CASE ('smp')
         IF (SMP_SEEN) THEN
            ERROR_CODE = 97006
            ERROR_MESSAGE = 'OPTION "smp" MUST NOT BE SPECIFIED MORE THAN ONCE.'
            RETURN
         ENDIF
         IF (VERIFY(ARG(IEQ+1:), '0123456789') /= 0) THEN
            ERROR_CODE = 97007
            ERROR_MESSAGE = 'OPTION "smp" REQUIRES A NON-NEGATIVE INTEGER, GOT "' // ARG(IEQ+1:) // '".'
            RETURN
         ENDIF
         READ(ARG(IEQ+1:),*,IOSTAT=STATUS) SMP_VALUE
         IF (STATUS /= 0) THEN
            ERROR_CODE = 97008
            ERROR_MESSAGE = 'OPTION "smp" IS OUTSIDE THE SUPPORTED INTEGER RANGE.'
            RETURN
         ENDIF
         SMP_SEEN = .TRUE.
      CASE DEFAULT
         ERROR_CODE = 97009
         ERROR_MESSAGE = 'UNKNOWN COMMAND-LINE KEYWORD "' // ARG(:IEQ-1) // '".'
      END SELECT

      END SUBROUTINE PARSE_KEYWORD_ARGUMENT
   END MODULE COMMAND_LINE_PARSER
