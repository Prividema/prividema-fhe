#include "pvda/common/status.h"

const char* pvda_status_get_message(PvdaStatus status)
{
	switch (status)
	{
		case PVDA_STATUS_OK:
			return "success";
		case PVDA_STATUS_ALLOC:
			return "memory allocation failed";
		case PVDA_STATUS_INVALID_ARGUMENT:
			return "invalid argument";
		case PVDA_STATUS_SIZE_MISMATCH:
			return "size mismatch";
		case PVDA_STATUS_BACKEND:
			return "backend error";
		case PVDA_STATUS_RNG:
			return "random number generator error";
	}
	return "unknown status";
}
