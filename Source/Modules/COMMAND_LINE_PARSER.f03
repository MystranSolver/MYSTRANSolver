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

   PUBLIC :: PARSE_COMMAND_LINE, PRINT_COMMAND_LINE_HELP

   CONTAINS

      SUBROUTINE PARSE_COMMAND_LINE ( FILNAM, SMP_VALUE, ACTION, ERROR_MESSAGE )

      CHARACTER(LEN=*), INTENT(OUT)              :: FILNAM
      INTEGER(LONG), INTENT(OUT)                 :: SMP_VALUE, ACTION
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)  :: ERROR_MESSAGE

      CHARACTER(LEN=:), ALLOCATABLE              :: ARG
      INTEGER(LONG)                             :: I, NARG
      LOGICAL                                   :: SMP_SEEN

! **********************************************************************************************************************************
      FILNAM = ' '
      SMP_VALUE = 0
      ACTION = CLI_RUN
      ERROR_MESSAGE = ''
      SMP_SEEN = .FALSE.
      NARG = COMMAND_ARGUMENT_COUNT()
      IF (NARG == 0) RETURN

      CALL READ_ARGUMENT ( 1_LONG, ARG, ERROR_MESSAGE )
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
            ERROR_MESSAGE = 'The input deck name must not be empty.'
            RETURN
         ENDIF
         IF (ARG(1:1) == '-' .OR. INDEX(ARG, '=') /= 0) THEN
            ERROR_MESSAGE = 'Expected an input deck name or a standalone option, got "' // ARG // '".'
            RETURN
         ENDIF
         IF (LEN(ARG) > LEN(FILNAM)) THEN
            ERROR_MESSAGE = 'The input deck name exceeds the supported filename length.'
            RETURN
         ENDIF
         FILNAM = ARG
      END SELECT

      IF (ACTION /= CLI_RUN) THEN
         IF (NARG /= 1) ERROR_MESSAGE = 'Option "' // ARG // '" must be used alone.'
         RETURN
      ENDIF

      DO I=2,NARG
         CALL READ_ARGUMENT ( I, ARG, ERROR_MESSAGE )
         IF (LEN(ERROR_MESSAGE) /= 0) RETURN
         CALL PARSE_KEYWORD_ARGUMENT ( ARG, SMP_VALUE, SMP_SEEN, ERROR_MESSAGE )
         IF (LEN(ERROR_MESSAGE) /= 0) RETURN
      ENDDO

      END SUBROUTINE PARSE_COMMAND_LINE


      SUBROUTINE READ_ARGUMENT ( I, ARG, ERROR_MESSAGE )

      INTEGER(LONG), INTENT(IN)                  :: I
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)  :: ARG, ERROR_MESSAGE

      INTEGER(LONG)                             :: NC_ARG, STATUS

! **********************************************************************************************************************************
      ERROR_MESSAGE = ''
      CALL GET_COMMAND_ARGUMENT ( I, LENGTH=NC_ARG, STATUS=STATUS )
      IF (STATUS /= 0) THEN
         ERROR_MESSAGE = 'Unable to retrieve a command-line argument.'
         RETURN
      ENDIF

      ALLOCATE(CHARACTER(LEN=NC_ARG) :: ARG)
      IF (NC_ARG == 0) RETURN
      CALL GET_COMMAND_ARGUMENT ( I, VALUE=ARG, STATUS=STATUS )
      IF (STATUS /= 0) ERROR_MESSAGE = 'Unable to retrieve a command-line argument.'

      END SUBROUTINE READ_ARGUMENT


      SUBROUTINE PARSE_KEYWORD_ARGUMENT ( ARG, SMP_VALUE, SMP_SEEN, ERROR_MESSAGE )

      CHARACTER(LEN=*), INTENT(IN)               :: ARG
      INTEGER(LONG), INTENT(INOUT)               :: SMP_VALUE
      LOGICAL, INTENT(INOUT)                     :: SMP_SEEN
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)  :: ERROR_MESSAGE

      INTEGER(LONG)                             :: IEQ, STATUS

! **********************************************************************************************************************************
      ERROR_MESSAGE = ''
      IEQ = INDEX(ARG, '=')
      IF (IEQ <= 1 .OR. IEQ == LEN(ARG)) THEN
         ERROR_MESSAGE = 'Expected keyword=value after the input deck, got "' // ARG // '".'
         RETURN
      ENDIF

      SELECT CASE (ARG(:IEQ-1))
      CASE ('smp')
         IF (SMP_SEEN) THEN
            ERROR_MESSAGE = 'Option "smp" must not be specified more than once.'
            RETURN
         ENDIF
         IF (VERIFY(ARG(IEQ+1:), '0123456789') /= 0) THEN
            ERROR_MESSAGE = 'Option "smp" requires a non-negative integer, got "' // ARG(IEQ+1:) // '".'
            RETURN
         ENDIF
         READ(ARG(IEQ+1:),*,IOSTAT=STATUS) SMP_VALUE
         IF (STATUS /= 0) THEN
            ERROR_MESSAGE = 'Option "smp" is outside the supported integer range.'
            RETURN
         ENDIF
         SMP_SEEN = .TRUE.
      CASE DEFAULT
         ERROR_MESSAGE = 'Unknown command-line keyword "' // ARG(:IEQ-1) // '".'
      END SELECT

      END SUBROUTINE PARSE_KEYWORD_ARGUMENT


      SUBROUTINE PRINT_COMMAND_LINE_HELP ( UNT )

      INTEGER(LONG), INTENT(IN) :: UNT

! **********************************************************************************************************************************
      WRITE(UNT,'(A)') ' Usage: mystran [deck [keyword=value ...]]'
      WRITE(UNT,'(A)') '        mystran --version'
      WRITE(UNT,'(A)') '        mystran --licenses'
      WRITE(UNT,'(A)') '        mystran --help | -h'
      WRITE(UNT,'(A)') ' '
      WRITE(UNT,'(A)') ' Run a deck:        mystran deck.bdf'
      WRITE(UNT,'(A)') ' Run with options:  mystran deck.bdf smp=8'
      WRITE(UNT,'(A)') ' Keyword=value pairs must follow the deck name; keywords are case-sensitive.'
      WRITE(UNT,'(A)') ' smp=N: non-negative integer (default 0); stored for future threading control.'
      WRITE(UNT,'(A)') '        This option does not yet change the number of threads.'
      WRITE(UNT,'(A)') ' '
      WRITE(UNT,'(A)') ' --version    Show version and build information.'
      WRITE(UNT,'(A)') ' --licenses   Show licenses for MYSTRAN and bundled libraries.'
      WRITE(UNT,'(A)') ' --help, -h   Show this help.'
      WRITE(UNT,'(A)') ' These options must be used alone. With no arguments, prompt for a deck name.'

      END SUBROUTINE PRINT_COMMAND_LINE_HELP

   END MODULE COMMAND_LINE_PARSER
