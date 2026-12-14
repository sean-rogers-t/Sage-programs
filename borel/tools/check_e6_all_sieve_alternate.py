"""Fresh process for the alternate-prime mixed-support width test."""
import sys

from check_e6_all_sieve import main


if __name__ == "__main__":
    sys.argv.insert(1, "--alternate")
    main()
