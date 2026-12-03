#!/bin/sh
set -eu
exec /tmp/r19-wide-final "$@" --bloom-mib 512
