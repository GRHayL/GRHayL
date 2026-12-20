#!/bin/sh
# Keep the original HDF5 prefix argument and use configure's library sources.
case ${1-} in
    -h|--help)
        echo "Usage: ./generate_makefile.sh [HDF5_PREFIX | configure options]"
        echo "Run make to build lib/libgrhayl.a. Use -r to reconfigure."
        echo
        exec ./configure --help ;;
    -*) ;;
    *)
        if [ "$#" -gt 1 ]; then
            echo "Usage: ./generate_makefile.sh [HDF5_PREFIX | configure options]" >&2
            exit 1
        fi
        if [ "$#" -eq 1 ]; then
            set -- "--hdf5dir=$1"
        fi ;;
esac

exec ./configure --static-default "$@"
