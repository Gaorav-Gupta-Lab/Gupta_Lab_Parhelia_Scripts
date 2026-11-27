"""
This will set up a Parhelia Omni Stainer Protocol using the Opentrons OT-2 robot.
Done in Gaorav Gupta's lab.
Author: Dennis Simpson
Address:    University of North Carolina at Chapel Hill
            Lineberger Comprehensive Cancer Center
            Chapel Hill, NC 27599
email: dennis@email.unc.edu
Copyright:  2027
"""


from opentrons import protocol_api
from collections import defaultdict
from types import SimpleNamespace
from contextlib import suppress
import math
import datetime
import csv
import os
import Tool_Box as ToolBox

# metadata
metadata = {
    'protocolName': 'ImmunoFluorescence v0.0.1',
    'author': 'Dennis Simpson <dennis@email.unc.edu>',
    'description': 'Run a Parhelia Omni Stainer Protocol'
    }

# requirements
requirements = {"robotType": "OT-2", "apiLevel": "2.28"}


def add_parameters(parameters: protocol_api.Parameters):
    """
    Parse the TSV file and fill in some parameter information.  This is duplicated from Utilities.  I don't know
    another method to pass the information when on the robot.

    @param parameters:
    """
    # TSV file location on OT-2
    tsv_file_path = "{0}var{0}lib{0}jupyter{0}notebooks{0}ProcedureFile.tsv".format(os.sep)

    # If not on the OT-2, get temp TSV file location on Windows Computers for simulation
    if not os.path.isfile(tsv_file_path):
        tsv_file_path = "C:{0}Users{0}{1}{0}Documents{0}TempTSV.tsv".format(os.sep, os.getlogin())

    line_num = 0
    options_dictionary = defaultdict(str)
    sample_dictionary = defaultdict(list)
    index_file = list(csv.reader(open(tsv_file_path), delimiter='\t'))

    for line in index_file:
        if line_num == 0:
            options_dictionary["Version"] = line[1]
            options_dictionary["Template"] = line[0].strip("#")
        line_num += 1
        col_count = len(line)
        tmp_line = []
        sample_key = ""
        if col_count > 0 and "#" not in line[0] and len(line[0].split("#")[0]) > 0:
            # Skip any lines that are blank or comments.
            for i in range(7):
                try:
                    line[i] = line[i].split("#")[0]  # Strip out end-of-line comments.
                except IndexError:
                    continue

                if i == 0 and "--" in line[0]:
                    key = line[0].strip('--')
                    key_value = line[1]
                    if "Target_" in key or "PositiveControl_" in key:
                        try:
                            key_value = (line[1], line[2], line[3])
                        except IndexError:
                            pass
                    options_dictionary[key] = key_value
                elif "--" not in line[0] and int(line[0]) < 12:
                    sample_key = line[0], line[1]
                    tmp_line.append(line[i])
            if sample_key:
                sample_dictionary[sample_key] = tmp_line

    args = SimpleNamespace(**options_dictionary)

    # We have limited space for the run_label.  To make sure the label is unique,
    # I use the unix timestamp for the run_date.
    run_date = datetime.datetime.today().strftime("%f")
    if "Illumina_Dual_Indexing" in args.Template:
        run_type = "Dual_Indexing"
    else:
        run_type = args.Template.split(" ")[1]

    # This is used by the Opentrons app to make each run unique.
    parameters.add_str(
        variable_name="run_label",
        display_name="{} {} {}".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "Run Label", "value": "{} {} {}".format(run_type, args.User, run_date)},],
        default="{} {} {}".format(run_type, args.User, run_date),
    )

    parameters.add_str(
        variable_name="left_pipette",
        display_name="Left Pipette".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "P20 Single Gen2", "value": "p20_single_gen2"},
            {"display_name": "P300 Single Gen2", "value": "p300_single_gen2"},],
        default="p300_single_gen2",
    )

    parameters.add_str(
        variable_name="right_pipette",
        display_name="Right Pipette".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "P20 Single Gen2", "value": "p20_single_gen2"},
            {"display_name": "P300 Single Gen2", "value": "p300_single_gen2"},],
        default="p20_single_gen2",
    )


def run(protocol: protocol_api.ProtocolContext):

    protocol.comment(protocol.params.run_label)
    protocol.set_rail_lights(True)

    #Parse the parameter file into an object.
    utility = Utilities(protocol)
    sample_parameters, args = utility.parse_sample_template()

    utility.labware_parsing()

    left_tipracks, right_tipracks = utility.tipracks
    labware, slot_dict = utility.deck_layout

    # Pipettes
    left_pipette = protocol.load_instrument(protocol.params.left_pipette, 'left', tip_racks=left_tipracks)
    right_pipette = protocol.load_instrument(protocol.params.right_pipette, 'right', tip_racks=right_tipracks)

    # Set the location of the first tip in the tipbox.
    with suppress(IndexError):
        left_pipette.starting_tip = left_tipracks[0].wells_by_name()[args.LeftPipetteFirstTip.upper()]
    with suppress(IndexError):
        right_pipette.starting_tip = right_tipracks[0].wells_by_name()[args.RightPipetteFirstTip.upper()]

    # Turn off rail lights for actual run.
    if not protocol.is_simulating():
        protocol.set_rail_lights(False)

    ToolBox.debug_messenger(args)
    exit("Dragons")

class Utilities:
    def __init__(self, protocol):

        # TSV file location on OT-2
        tsv_file_path = "{0}var{0}lib{0}jupyter{0}notebooks{0}ProcedureFile.tsv".format(os.sep)
        self.on_ot2 = True
        # If not on the OT-2, get temp TSV file location on Windows Computers for simulation
        if not os.path.isfile(tsv_file_path):
            self.on_ot2 = False
            tsv_file_path = "C:{0}Users{0}{1}{0}Documents{0}TempTSV.tsv".format(os.sep, os.getlogin())

        self.parameter_file = tsv_file_path
        self.sample_dictionary = defaultdict(list)
        self.protocol = protocol
        self.args = None
        self.slot_list = \
            ["Slot1", "Slot2", "Slot3", "Slot4", "Slot5", "Slot6", "Slot7", "Slot8", "Slot9", "Slot10", "Slot11"]
        self.tipbox_dict = \
            {"p10_multi": "opentrons_96_tiprack_10ul", "p10_single": "opentrons_96_tiprack_10ul",
             "p20_single_gen2": ["opentrons_96_tiprack_20ul", "opentrons_96_filtertiprack_20ul"],
             "p300_single_gen2": ["opentrons_96_tiprack_300ul", "opentrons_96_filtertiprack_200ul"]
             }
        self._labware_dict = {}
        self._slot_dict = {}
        self._left_tiprack_list = []
        self._right_tiprack_list = []
        self.left_pipette = None
        self.right_pipette = None

    def dispense_reagent_mix(self, labware_dict, target_well_dict, target_info_dict, left_pipette, right_pipette):
        """
        This will dispense our master mixes into each well.

        @param target_info_dict:
        @param labware_dict:
        @param target_well_dict:
        @param left_pipette:
        @param right_pipette:
        @return:
        """

        sample_destination_labware = labware_dict[self.args.PCR_PlateSlot]

        # Dispense reagents into all wells
        reagent_aspirated = float(self.args.MasterMixPerRxn)

        for target in target_well_dict:
            reagent_slot = self.args.ReagentSlot
            if "Illumina_Dual_Indexing" in self.args.Template:
                reagent_source_well = self.args.PCR_ReagentWell
                reagent_well_vol = float(self.args.TotalReagentVolume)
            else:
                reagent_source_well = target_info_dict[int(target)][1]
                reagent_well_vol = float(target_info_dict[int(target)][2])

            target_well_list = target_well_dict[target]
            reagent_source_labware = labware_dict[reagent_slot]
            reagent_well_dia = reagent_source_labware[reagent_source_well].diameter

            reagent_pipette = \
                self.pipette_selection(left_pipette, right_pipette, float(self.args.MasterMixPerRxn))

            if "Illumina_Dual_Indexing" not in self.args.Template:
                #  If there is no reagent to pipette, then there should be no log entry.
                if target_info_dict[int(target)][1] == "0.0":
                    self.protocol.comment("\nDispensing {} target with {}"
                                          .format(target_info_dict[int(target)][1], reagent_pipette))
            else:
                self.protocol.comment("\nDispensing Master Mix with {}".format(reagent_pipette))

            for well in target_well_list:
                reagent_tip_height = self.res_tip_height(reagent_well_vol - reagent_aspirated, reagent_well_dia)
                self.pipette_reagents(reagent_pipette,
                                         reagent_source_labware[reagent_source_well].bottom(reagent_tip_height),
                                         sample_destination_labware[well], float(self.args.MasterMixPerRxn),
                                         NewTip=False, MixReaction=False, touch=True, MixVolume=None
                                         )

                reagent_aspirated += float(self.args.MasterMixPerRxn)

            # Drop any tips the pipettes might have.
            if "Illumina_Dual_Indexing" not in self.args.Template:
                self.drop_any_tips([left_pipette, right_pipette])
        self.drop_any_tips([left_pipette, right_pipette])

    @staticmethod
    def drop_any_tips(pipettes):
        for pipette in pipettes:
            try:
                if pipette.has_tip:
                    pipette.drop_tip()
            except AttributeError:
                pass

    def pipette_reagents(self, pipette, source_location, destination_location, volume, NewTip, MixReaction,
                         touch=False, MixVolume=None):
        """
        Generic function to dispense material into designated well.
        @param MixVolume:
        @param pipette:
        @param source_location:
        @param destination_location:
        @param volume:
        @param NewTip:
        @param MixReaction:
        @param touch:
        @return:
        """

        def tip_touch():
            pipette.touch_tip(radius=0.79, v_offset=-2, speed=10)

        if NewTip:
            if pipette.has_tip:
                pipette.drop_tip()

        if not pipette.has_tip:
            pipette.pick_up_tip()

        pipette.aspirate(volume, source_location, rate=0.75)
        if touch:
            tip_touch()

        pipette.dispense(volume, destination_location, rate=0.75)

        if not MixReaction:
            pipette.blow_out()

        if MixReaction:
            v = float(self.args.PCR_Volume)
            if MixVolume:
                v = MixVolume
            vol = round(v * 0.65, ndigits=1)
            pipette.mix(repetitions=4, volume=vol, rate=2.0)
            pipette.blow_out()
            tip_touch()

        if touch:
            tip_touch()

        if NewTip:
            pipette.drop_tip()

        return pipette

    def res_tip_height(self, res_vol, well_dia):
        """
        Calculate the height of the liquid in a reservoir and return the value to set the pipette tip height.
        This works for both conical shapes and cylinders.
        @param res_vol:
        @param well_dia:
        @return:
        """
        cone_vol = self.labware_cone_volume(self.args.ReagentSlot)
        bottom_offset = float(self.args.BottomOffset)
        cone_height = (3 * cone_vol / (math.pi * ((well_dia / 2) ** 2)))

        if cone_vol > 500:
            offset = 11
            cone_offset = 5
        else:
            offset = 5
            cone_offset = 2

        if res_vol > cone_vol:
            height = ((res_vol - cone_vol) / (math.pi * ((well_dia / 2) ** 2))) - offset + cone_height
        else:
            height = (3 * res_vol / (math.pi * ((well_dia / 2) ** 2))) - cone_offset

        if height < bottom_offset:
            height = bottom_offset

        return round(height, ndigits=1)

    def labware_cone_volume(self, labware_slot):
        """
        Based on the labware and reservoir return the volume at which the cylinder shape transitions to the
        conical shape.

        @param labware_slot:
        @return:
        """
        cone_vol = 200
        labware = getattr(self.args, "Slot{}".format(labware_slot), "")

        if "_1.5ml" in labware:
            cone_vol = 415

        elif "_5000ul_" in labware:
            cone_vol = 1300

        return cone_vol

    @staticmethod
    def pipette_selection(left_pipette, right_pipette, volume):
        """
        Function to select a pipette based on expected volumes.  Will also adjust volume is pipette needs to pick up >1x
        @param left_pipette:
        @param right_pipette:
        @param volume:
        @return:
        """
        # ToDo: This will not run on a FLEX and is error prone.  Need to allow more pipettes
        pipette = ""
        if volume > 20:
            if "P300 Single-Channel GEN2" in str(right_pipette):
                pipette = right_pipette
            else:
                pipette = left_pipette
        elif volume <= 20:
            if "P20 Single-Channel GEN2" in str(left_pipette):
                pipette = left_pipette
            else:
                pipette = right_pipette

        return pipette

    def dispense_water(self, water_well_dict, left_pipette, right_pipette):
        """
        This will dispense water into any wells that require it in the PCR destination plate/tubes only.
        Water for dilutions is dispensed as needed.

        @param water_well_dict:
        @param left_pipette:
        @param right_pipette:
        @return:
        """

        # reagent_labware = self._labware_dict[self.args.ReagentSlot]
        sample_destination_labware = self._labware_dict[self.args.PCR_PlateSlot]
        '''
        bottom_offset = float(args.BottomOffset)
        cone_vol = Utilities.labware_cone_volume(args, reagent_labware)
        water_res_well_dia = reagent_labware[args.WaterResWell].diameter
        water_tip_height = Utilities.res_tip_height(float(args.WaterResVol), water_res_well_dia, cone_vol, bottom_offset)
        water_aspirated = 0
        '''

        destination_wells = []
        dispense_vol = []
        water_aspirated = 0

        for well in water_well_dict:
            destination_wells.append(sample_destination_labware[well])
            # destination_wells.append(well)
            dispense_vol.append(round(float(water_well_dict[well]), 2))
            water_aspirated += water_well_dict[well]

        water_aspirated = round(water_aspirated, 2)
        if min(dispense_vol) <= 9:
            volume = max(dispense_vol)
        else:
            volume = water_aspirated

        # Define the pipette for dispensing the water.
        water_pipette = self.pipette_selection(left_pipette, right_pipette, volume)
        self.protocol.comment("\nDistributing water with {} pipette".format(water_pipette))

        # Use custom distribute command to dispense water.
        self.distribute_reagents(water_pipette, destination_wells, dispense_vol)

        self.drop_any_tips([left_pipette, right_pipette])

        return water_aspirated

    def distribute_reagents(self, pipette, destination_wells, dispense_vol):
        """
        Dispense reagents using a custom distribute function.
        @param pipette:
        @param destination_wells:
        @param dispense_vol:
        """

        # ToDo: This needs work.
        p20_default_rate = 7.50
        p300_default_rate = 75.0
        #  p300_default_rate = 92.86
        # p20 = False
        source_well = self._labware_dict[self.args.ReagentSlot][self.args.WaterResWell]

        p20_tips = False
        p200_tips = False
        p300_tips = False

        if "p300_single_gen2" in self.protocol.params.left_pipette and "P300 Single-Channel GEN2" in str(pipette):
            if any("300" in str(s) for s in self._left_tiprack_list):
                p300_tips = True
            elif any("200" in str(s) for s in self._left_tiprack_list):
                p200_tips = True
        elif "p20_single_gen2" in self.protocol.params.left_pipette and "P20 Single-Channel GEN2" in str(pipette):
            p20_tips = True
        elif "p300_single_gen2" in self.protocol.params.right_pipette and "P300 Single-Channel GEN2" in str(pipette):
            if any("300" in str(s) for s in self._left_tiprack_list):
                p300_tips = True
            elif any("200" in str(s) for s in self._left_tiprack_list):
                p200_tips = True
        elif "p20_single_gen2" in self.protocol.params.right_pipette and "P20 Single-Channel GEN2" in str(pipette):
            p20_tips = True

        if p20_tips:
            max_tip_vol = 19.0
        elif p200_tips:
            max_tip_vol = 195.0
        elif p300_tips:
            max_tip_vol = 295.0

        if "P300 Single-Channel GEN2" in str(pipette):
            # print("Distributing Water With P300 Single-Channel GEN2")
            # touch = False
            # r = 0.25
            # s = 10
            default_rate = p300_default_rate
            pipette.flow_rate.aspirate = 30
            pipette.flow_rate.dispense = 10
            pipette.flow_rate.blow_out = 50
            disposal_vol = 30

        elif "P20 Single-Channel GEN2" in str(pipette):
            print("Distributing Water With P20 Single-Channel GEN2")
            # p20 = True
            # touch = False
            # r = 0.80
            # s = 10
            default_rate = p20_default_rate
            pipette.flow_rate.aspirate = 6.5
            pipette.flow_rate.dispense = 5.0
            pipette.flow_rate.blow_out = 7.0
            disposal_vol = 2.0

        total_vol = 0
        # p20_vol = 0.0
        # p20_dispense_list = []
        # p20_destination_wells = []
        water_res_vol = float(self.args.WaterResVol)

        tip_vol = 0.0
        dispense_list = []
        well_distribution = []

        if not pipette.has_tip:
            pipette.pick_up_tip()

        i = 0

        # Trying to keep the tip from being submerged in the source well liquid
        for volume, dest_well in zip(dispense_vol, destination_wells):
            total_vol += volume
            tip_vol += volume
            dispense_list.append(volume)
            well_distribution.append(dest_well)
            i += 1

            # For some reason this value is getting 1e-5 added to it occasionally.  Rounding corrects this.
            tip_vol = round(tip_vol, 1)

            # Need to keep the volume in the tips below their max vol while dynamically changing the tip height.
            #  My hack to get a dispense like function that will keep the same tip
            if i == len(dispense_vol) or dispense_vol[i] + tip_vol + disposal_vol >= max_tip_vol:
                water_res_vol = round(water_res_vol, 1)
                height = self.res_tip_height(water_res_vol, source_well.diameter)
                aspirated_vol = tip_vol + disposal_vol

                pipette.aspirate(volume=aspirated_vol, location=source_well.bottom(height))

                for destination_well, dispensed_vol in zip(well_distribution, dispense_list):
                    if dispensed_vol > 0:
                        pipette.dispense(volume=dispensed_vol, location=destination_well)

                pipette.blow_out(source_well)
                water_res_vol -= tip_vol
                tip_vol = 0.0
                del dispense_list[:i]
                del well_distribution[:i]

        # Reset flow rates to default values
        pipette.flow_rate.aspirate = default_rate
        pipette.flow_rate.dispense = default_rate
        pipette.flow_rate.blow_out = default_rate

    @ property
    def tipracks(self):
        return self._left_tiprack_list, self._right_tiprack_list

    @ property
    def deck_layout(self):
        return self._labware_dict, self._slot_dict

    def labware_parsing(self):
        for i in range(11):
            labware = getattr(self.args, "{}".format(self.slot_list[i]))

            if labware:
                self._slot_dict[str(i + 1)] = labware
                self._labware_dict[str(i + 1)] = self.protocol.load_labware(labware, str(i + 1))

                if labware in self.tipbox_dict[self.protocol.params.left_pipette]:
                    self._left_tiprack_list.append(self._labware_dict[str(i + 1)])
                elif labware in self.tipbox_dict[self.protocol.params.right_pipette]:
                    self._right_tiprack_list.append(self._labware_dict[str(i + 1)])

    def plate_layout(self, slot):
        """
        Define the destination layout for the reactions.  Can be 384-well, 96-well plate or 8-well strip tubes
        @return:
        """

        labware = self._slot_dict[slot]

        column_count = 0
        row_count = 0
        if "384_" in labware:
            column_count = 32
            row_count = 12
        elif "96_" or "8_well" or "ddpcr_plate" in labware:
            column_count = 12
            row_count = 8

        layout_data = defaultdict(list)
        plate_layout_by_column = []

        # This is the index when using strip tubes.
        column_index = [1, 3, 5, 7, 9, 11, 12]
        row_labels = \
            ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P", "Q", "R", "S", "T",
             "U", "V", "W", "X", "Y", "Z"]

        for c in range(column_count):

            if "8_well" in labware:
                # Strip tubes are in every other column.
                c = column_index[c]
            else:
                # Humans don't do well with 0-based labels.
                c += 1

            for r in range(row_count):
                layout_data[row_labels[r]] = [''] * column_count
                plate_layout_by_column.append("{}{}".format(row_labels[r], c))

        return plate_layout_by_column, layout_data

    def parse_sample_template(self):
        """
        Parse the TSV file and return data objects to run def.
        @return:
        """
        line_num = 0
        options_dictionary = defaultdict(str)
        index_file = list(csv.reader(open(self.parameter_file), delimiter='\t'))

        for line in index_file:
            if line_num == 0:
                options_dictionary["Version"] = line[1]
                options_dictionary["Template"] = line[0].strip("#")
            line_num += 1
            col_count = len(line)
            tmp_line = []
            sample_key = ""
            if col_count > 0 and "#" not in line[0] and len(line[0].split("#")[0]) > 0:
                # Skip any lines that are blank or comments.
                for i in range(7):
                    try:
                        line[i] = line[i].split("#")[0]  # Strip out end-of-line comments.
                    except IndexError:
                        continue

                    if i == 0 and "--" in line[0]:
                        key = line[0].strip('--')
                        key_value = line[1]

                        # ToDo:  This needs to be refactored to use a more robust method of parsing command line options.
                        if options_dictionary["Template"] != " Illumina_Dual_Indexing" and "Target_" in key or "PositiveControl_" in key:
                            try:
                                key_value = (line[1], line[2], line[3])
                            except IndexError:
                                pass
                            options_dictionary[key] = key_value

                        options_dictionary[key] = key_value
                    elif "--" not in line[0] and int(line[0]) < 12:
                        sample_key = line[0], line[1]
                        tmp_line.append(line[i])
                if sample_key:
                    self.sample_dictionary[sample_key] = tmp_line

        self.args = SimpleNamespace(**options_dictionary)

        self.args.UseTemperatureModule = self.to_bool(self.args.UseTemperatureModule)

        return self.sample_dictionary, self.args

    @staticmethod
    def to_bool(val: str) -> bool:
        # distutilis strtobool has been deprecated and removed from Python.
        return str(val).strip().lower() in ('y', 'yes', 't', 'true', 'on', '1')

