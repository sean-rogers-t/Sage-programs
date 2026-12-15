"""Replay the E8 mixed-support sieve with its disjoint initial prime set."""
import sys

from check_e8_all_sieve import main


if __name__ == "__main__":
    sys.argv.insert(1, "--alternate")
    main()
