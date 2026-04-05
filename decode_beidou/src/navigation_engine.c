/*------------------------------------------------------------------------------
*
* @author: Mehmet Kaan Erol
*
------------------------------------------------------------------------------*/

#include "../include/beidou_subframe.h"
#include <stdlib.h>
#include <stdio.h>

int32_t temp_toe;

void catch_subframe_data_D1(uint32_t *word, uint8_t svId, BeiDouNavData *data)
{
    uint8_t pageId = 0, frameid = 0;

    Word1 how;
    how.word = word[0];
    frameid  = how.fraid;

    printf("\nframeid: %d", frameid);

    switch (frameid)
    {
        case 1:
        {
            BeiDouD1Subframe1 *b1_data = (BeiDouD1Subframe1*)malloc(sizeof(BeiDouD1Subframe1)*1);
            BeiDouD1Subframe1_parse(word, b1_data);
            BeiDouD1Subframe1_decode(data, svId, b1_data);
            free(b1_data);
            break;
        }
        case 2:
        {
            BeiDouD1Subframe2 *b2_data = (BeiDouD1Subframe2*)malloc(sizeof(BeiDouD1Subframe2)*1);
            BeiDouD1Subframe2_parse(word, b2_data);
            BeiDouD1Subframe2_decode(data, svId, b2_data);
            free(b2_data);
            break;
        }
        case 3:
        {
            BeiDouD1Subframe3 *b3_data = (BeiDouD1Subframe3*)malloc(sizeof(BeiDouD1Subframe3)*1);
            temp_toe = data->eph1[svId-1].Toe;
            BeiDouD1Subframe3_parse(word, b3_data);
            BeiDouD1Subframe3_decode(data, svId, b3_data);
            free(b3_data);
            break;
        }
        default:
            break;
    }
}
