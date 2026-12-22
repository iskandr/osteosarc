"""Interruptible pysam view for HTTP requests and record-limited BAM pipes.

The parent owns the deadline and can stop the stream on the first excess
record, even while the native call is blocked inside HTSlib.
"""

import sys

import pysam

if __name__ == "__main__":
    args = sys.argv[1:]
    try:
        if "-o" in args:
            pysam.samtools.view(*args, catch_stdout=False)
        else:
            # Header and count are small text outputs captured by the dispatcher.
            text = pysam.samtools.view(*args)
            if not isinstance(text, str):
                sys.exit("Expected a SAM header or a record count")
            sys.stdout.write(text)
    except pysam.SamtoolsError as error:
        sys.exit(str(error))
